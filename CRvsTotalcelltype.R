library(readr)
library(dplyr)
library(janitor)
library(stringr)
library(ggplot2)

# -------------------------
# SETTINGS
# -------------------------
cr_list  <- "brain-enriched-final-with-par.csv"
e3_list_file <- "top_483_brain_enriched_gene_names.csv"

top_n_celltypes <- 30
eps <- 1e-12
pal <- c("#313695","#74add1","#ffffbf","#f46d43","#a50026")

# HPA downloads (nCPM)
expr_zip <- "rna_single_cell_type.tsv.zip"
expr_url <- "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"

meta_zip <- "rna_single_cell_type_cell_types.tsv.zip"
meta_url <- "https://www.proteinatlas.org/download/tsv/rna_single_cell_type_cell_types.tsv.zip"

# -------------------------
# Helpers
# -------------------------
clean_gene <- function(x) {
  x <- toupper(str_trim(as.character(x)))
  x <- str_split_fixed(x, "///|\\|\\||;", 2)[,1]
  x <- str_trim(x)
  x <- str_split_fixed(x, "\\s+", 2)[,1]
  str_trim(x)
}

read_gene_list <- function(path) {
  x <- read_csv(path, show_col_types = FALSE) %>% clean_names()
  col <- dplyr::case_when(
    "gene" %in% names(x) ~ "gene",
    "gene_symbol" %in% names(x) ~ "gene_symbol",
    ncol(x) == 1 ~ names(x)[1],
    TRUE ~ NA_character_
  )
  if (is.na(col)) stop("Gene list must have column 'gene'/'gene_symbol' or be 1-column: ", path)
  x %>%
    transmute(gene = clean_gene(.data[[col]])) %>%
    filter(!is.na(gene), gene != "") %>%
    distinct() %>%
    pull(gene)
}

# -------------------------
# 0) Download HPA tables (once) + read
# -------------------------
if (!file.exists(expr_zip)) download.file(expr_url, expr_zip, mode = "wb")
if (!file.exists(meta_zip)) download.file(meta_url, meta_zip, mode = "wb")

hpa <- read.delim(unz(expr_zip, "rna_single_cell_type.tsv"), sep = "\t", check.names = FALSE)
ct_meta <- read.delim(unz(meta_zip, "rna_single_cell_type_cell_types.tsv"), sep = "\t", check.names = FALSE)

# -------------------------
# 1) Detect needed columns in HPA expression table
# -------------------------
cn <- names(hpa); cn_l <- tolower(cn)

gene_sym_col <- cn[which(cn_l %in% c("gene name","gene_name"))][1]
celltype_col <- cn[which(cn_l %in% c("cell type","cell_type"))][1]
ncpm_col     <- cn[which(cn_l %in% c("ncpm","n_cpm"))][1]

if (is.na(gene_sym_col) || is.na(celltype_col) || is.na(ncpm_col)) {
  stop("Could not find required columns in HPA expression. Run: print(names(hpa))")
}

# -------------------------
# 2) Brain-only cell types from HPA metadata
# -------------------------
if (!all(c("Cell type", "Cell type class") %in% names(ct_meta))) {
  stop("HPA cell-type metadata missing expected columns. Run: print(names(ct_meta))")
}

brain_ct <- ct_meta %>%
  filter(`Cell type class` %in% c("neuronal cells", "glial cells")) %>%
  pull(`Cell type`) %>%
  unique()

# remove retina/eye stuff
exclude_pat <- "retina|retinal|photoreceptor|mueller|müller|pigmented epithelial|cone|rod|amacrine|bipolar|ganglion|horizontal"
brain_ct <- brain_ct[!grepl(exclude_pat, brain_ct, ignore.case = TRUE)]

# OPTIONAL: if you want to remove Schwann (PNS glia), uncomment:
# brain_ct <- brain_ct[!grepl("schwann", brain_ct, ignore.case = TRUE)]

# -------------------------
# 3) Long expression from HPA (brain-only), using nCPM
# -------------------------
dat_long <- hpa %>%
  transmute(
    gene      = clean_gene(.data[[gene_sym_col]]),
    cell_type = str_trim(as.character(.data[[celltype_col]])),
    ncpm      = as.numeric(.data[[ncpm_col]])
  ) %>%
  filter(!is.na(gene), gene != "",
         !is.na(cell_type), cell_type != "",
         !is.na(ncpm)) %>%
  filter(cell_type %in% brain_ct)

# -------------------------
# 4) Load gene sets
# -------------------------
e3_genes <- read_gene_list(e3_list_file)

cr_df <- read_csv(cr_list, show_col_types = FALSE) %>% clean_names()
cr_genes <- cr_df %>%
  mutate(gene_clean = clean_gene(gene)) %>%
  pull(gene_clean) %>%
  unique()

# Keep only genes present in HPA brain data
hpa_genes <- unique(dat_long$gene)
e3_genes <- intersect(e3_genes, hpa_genes)
cr_genes <- intersect(cr_genes, hpa_genes)

# Circadian subset within baseline E3
cr_e3_genes <- intersect(cr_genes, e3_genes)

cat("Baseline E3 genes in HPA brain data:", length(e3_genes), "\n")
cat("Circadian ∩ E3 genes in HPA brain data:", length(cr_e3_genes), "\n")

if (length(cr_e3_genes) < 5) stop("Too few circadian∩E3 genes after intersection. Check lists/symbols.")

# Expected fraction by gene count (for enrichment-vs-expected metric)
expected_frac <- length(cr_e3_genes) / length(e3_genes)

# -------------------------
# 5) Compute TRUE percent share (0–100)
#    Use linear (nCPM+1) so this behaves like a real share
# -------------------------
sum_all <- dat_long %>%
  filter(gene %in% e3_genes) %>%
  group_by(cell_type) %>%
  summarise(sum_all = sum(ncpm + 1, na.rm = TRUE), .groups = "drop")

sum_cr <- dat_long %>%
  filter(gene %in% cr_e3_genes) %>%
  group_by(cell_type) %>%
  summarise(sum_cr = sum(ncpm + 1, na.rm = TRUE), .groups = "drop")

ct_share <- sum_all %>%
  inner_join(sum_cr, by = "cell_type") %>%
  mutate(
    frac = (sum_cr + eps) / (sum_all + eps),
    pct  = 100 * frac,
    # optional: enrichment vs expected by gene-count fraction
    log2_enrich_vs_expected = log2((frac + eps) / (expected_frac + eps))
  ) %>%
  arrange(desc(pct))

# -------------------------
# 6) Plot A: percent share (0–100)
# -------------------------
ct_top <- ct_share %>%
  slice_head(n = min(top_n_celltypes, nrow(ct_share))) %>%
  mutate(cell_type = factor(cell_type, levels = rev(cell_type)))

p_pct <- ggplot(ct_top, aes(y = cell_type)) +
  geom_segment(aes(x = 0, xend = pct, yend = cell_type, colour = pct), linewidth = 1.2) +
  geom_point(aes(x = pct, colour = pct), size = 3) +
  scale_colour_gradientn(colours = pal, guide = "none") +
  labs(
    x = "% of baseline E3 (Top-483) expression accounted for by circadian-linked E3",
    y = NULL,
    title = "Circadian-linked E3 share of the E3 program by brain cell type (HPA nCPM)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 8)
  )

h <- 0.28 * nrow(ct_top) + 1
ggsave("HPA_CR_E3_share_percent_top30.png", p_pct, width = 9, height = h, dpi = 300)
ggsave("HPA_CR_E3_share_percent_top30.pdf", p_pct, width = 9, height = h, device = cairo_pdf)

# -------------------------
# 7) Plot B (optional): enrichment vs expected (centered at 0)
# -------------------------
ct_top2 <- ct_share %>%
  arrange(desc(log2_enrich_vs_expected)) %>%
  slice_head(n = min(top_n_celltypes, nrow(ct_share))) %>%
  mutate(cell_type = factor(cell_type, levels = rev(cell_type)))

p_enrich <- ggplot(ct_top2, aes(y = cell_type)) +
  geom_vline(xintercept = 0, linewidth = 0.4, linetype = "dashed") +
  geom_segment(aes(x = 0, xend = log2_enrich_vs_expected, yend = cell_type, colour = log2_enrich_vs_expected),
               linewidth = 1.2) +
  geom_point(aes(x = log2_enrich_vs_expected, colour = log2_enrich_vs_expected), size = 3) +
  scale_colour_gradientn(colours = pal, guide = "none") +
  labs(
    x = "log2( observed share / expected share by gene count )",
    y = NULL,
    title = "Circadian enrichment within E3 program by brain cell type (vs expected)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 8)
  )

ggsave("HPA_CR_E3_enrich_vs_expected_top30.png", p_enrich, width = 9, height = h, dpi = 300)
ggsave("HPA_CR_E3_enrich_vs_expected_top30.pdf", p_enrich, width = 9, height = h, device = cairo_pdf)

# -------------------------
# 8) Save table
# -------------------------
write_csv(ct_share, "HPA_CR_E3_share_percent_all_celltypes.csv")

message("Done: percent-share plot (+ optional enrich-vs-expected plot) + CSV saved.")
