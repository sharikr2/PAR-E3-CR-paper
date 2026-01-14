library(readr)
library(dplyr)
library(janitor)
library(stringr)
library(ggplot2)

# -------------------------
# SETTINGS
# -------------------------
cr_list  <- "brain-enriched-final-with-par.csv"  # MUST include: gene, is_par_binding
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

stop_if_empty <- function(df, msg) if (nrow(df) == 0) stop(msg)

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

# OPTIONAL: drop Schwann if you want strict CNS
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

stop_if_empty(dat_long, "No rows after filtering HPA to brain_ct. Check cell type metadata filter.")

# -------------------------
# 4) Load baseline E3 + circadian list with PAR flags
# -------------------------
e3_genes <- read_gene_list(e3_list_file)

cr_df0 <- read_csv(cr_list, show_col_types = FALSE) %>% clean_names()
stopifnot(all(c("gene","is_par_binding") %in% names(cr_df0)))

# Clean and keep gene + PAR flag
cr_df <- cr_df0 %>%
  mutate(
    gene_clean = clean_gene(gene),
    par01 = case_when(
      is_par_binding %in% c(1, "1", TRUE, "TRUE", "true", "yes", "YES") ~ 1L,
      is_par_binding %in% c(0, "0", FALSE, "FALSE", "false", "no", "NO") ~ 0L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(!is.na(gene_clean), gene_clean != "") %>%
  filter(!is.na(par01)) %>%
  distinct(gene_clean, par01)

# Keep only genes present in HPA
hpa_genes <- unique(dat_long$gene)
e3_genes <- intersect(e3_genes, hpa_genes)

# circadian genes limited to baseline E3
cr_df <- cr_df %>%
  filter(gene_clean %in% e3_genes)

stop_if_empty(cr_df, "After intersecting with HPA + baseline E3, circadian table is empty.")

# split circadian∩E3 into PAR vs non-PAR
cr_e3_par    <- cr_df %>% filter(par01 == 1L) %>% pull(gene_clean) %>% unique()
cr_e3_nonpar <- cr_df %>% filter(par01 == 0L) %>% pull(gene_clean) %>% unique()
cr_e3_all    <- union(cr_e3_par, cr_e3_nonpar)

cat("Baseline E3 genes in HPA brain data:", length(e3_genes), "\n")
cat("Circadian∩E3 genes in HPA:", length(cr_e3_all), "\n")
cat("  PAR-binding circadian∩E3:", length(cr_e3_par), "\n")
cat("  non-PAR circadian∩E3:", length(cr_e3_nonpar), "\n")

if (length(cr_e3_par) < 5 || length(cr_e3_nonpar) < 5) {
  stop("Too few genes in PAR or non-PAR circadian subsets after intersection. Loosen filters or check gene symbols.")
}

expected_par_frac <- length(cr_e3_par) / length(cr_e3_all)

# -------------------------
# 5) Compute observed PAR share within circadian E3 program (SUM-based)
# -------------------------
sum_circ_all <- dat_long %>%
  filter(gene %in% cr_e3_all) %>%
  group_by(cell_type) %>%
  summarise(sum_circ_all = sum(ncpm + 1, na.rm = TRUE), .groups = "drop")

sum_circ_par <- dat_long %>%
  filter(gene %in% cr_e3_par) %>%
  group_by(cell_type) %>%
  summarise(sum_circ_par = sum(ncpm + 1, na.rm = TRUE), .groups = "drop")

ct_parshare <- sum_circ_all %>%
  inner_join(sum_circ_par, by = "cell_type") %>%
  mutate(
    obs_frac_par_within_circ = (sum_circ_par + eps) / (sum_circ_all + eps),
    # enrichment vs expected (by gene count)
    log2_enrich_vs_expected = log2((obs_frac_par_within_circ + eps) / (expected_par_frac + eps)),
    pct_par_within_circ = 100 * obs_frac_par_within_circ
  ) %>%
  arrange(desc(log2_enrich_vs_expected))

write_csv(ct_parshare, "HPA_PARshare_within_circadianE3_all_celltypes.csv")

# -------------------------
# 6) Plot: enrichment vs expected (centered at 0)
# -------------------------
ct_top <- ct_parshare %>%
  slice_head(n = min(top_n_celltypes, nrow(ct_parshare))) %>%
  mutate(cell_type = factor(cell_type, levels = rev(cell_type)))

rng <- range(ct_top$log2_enrich_vs_expected, na.rm = TRUE)
pad <- if (diff(rng) == 0) 0.1 else 0.15 * diff(rng)
xlim <- c(rng[1] - pad, rng[2] + pad)

p <- ggplot(ct_top, aes(y = cell_type)) +
  geom_vline(xintercept = 0, linewidth = 0.4, linetype = "dashed") +
  geom_segment(aes(x = 0, xend = log2_enrich_vs_expected, yend = cell_type, colour = log2_enrich_vs_expected),
               linewidth = 1.2) +
  geom_point(aes(x = log2_enrich_vs_expected, colour = log2_enrich_vs_expected), size = 3) +
  scale_colour_gradientn(colours = pal, guide = "none") +
  coord_cartesian(xlim = xlim) +
  labs(
    x = "log2( observed PAR share within circadian-E3 / expected PAR share by gene count )",
    y = NULL,
    title = "PAR enrichment within circadian-linked E3 program by brain cell type (HPA nCPM)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 8)
  )

h <- 0.28 * nrow(ct_top) + 1
ggsave("HPA_PAR_within_circadianE3_enrich_vs_expected_top30.png", p, width = 10, height = h, dpi = 300)
ggsave("HPA_PAR_within_circadianE3_enrich_vs_expected_top30.pdf", p, width = 10, height = h, device = cairo_pdf)

message("Done: HPA_PARshare_within_circadianE3_all_celltypes.csv + plot saved.")
