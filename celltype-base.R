# ==========================================
# HPA (Protein Atlas) — Brain-only cell types
# Mean nCPM across your gene set + Top-30 bar plot
# Outputs:
#   1) HPA_gene_nCPM_by_cell_type.csv
#   2) HPA_brain_top30_celltypes_mean_nCPM.csv
# ==========================================

library(tidyverse)

# ---- 1) Load your gene list ----
genes_df <- read.csv("top_483_brain_enriched_gene_names.csv")
my_genes <- unique(trimws(as.character(genes_df$gene_symbol)))
my_genes <- my_genes[!is.na(my_genes) & my_genes != ""]

# ---- 2) Download/read HPA "single cell type" expression table (nCPM) ----
expr_zip <- "rna_single_cell_type.tsv.zip"
expr_url <- "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"

if (!file.exists(expr_zip)) download.file(expr_url, expr_zip, mode = "wb")
hpa <- read.delim(unz(expr_zip, "rna_single_cell_type.tsv"), sep = "\t", check.names = FALSE)

# ---- 3) Robustly detect needed columns: Gene name (symbol), Cell type, nCPM ----
cn <- names(hpa); cn_l <- tolower(cn)

gene_sym_col <- cn[which(cn_l %in% c("gene name","gene_name"))][1]
celltype_col <- cn[which(cn_l %in% c("cell type","cell_type"))][1]
ncpm_col     <- cn[which(cn_l %in% c("ncpm","n_cpm"))][1]

if (is.na(gene_sym_col) || is.na(celltype_col) || is.na(ncpm_col)) {
  stop("Could not find required columns in HPA expression table. Run: print(names(hpa))")
}

# ---- 4) Filter to your genes + build gene x celltype matrix ----
hpa_sub <- hpa %>%
  filter(.data[[gene_sym_col]] %in% my_genes) %>%
  transmute(
    gene_symbol = as.character(.data[[gene_sym_col]]),
    cell_type   = as.character(.data[[celltype_col]]),
    nCPM        = as.numeric(.data[[ncpm_col]])
  )

mat <- hpa_sub %>%
  group_by(gene_symbol, cell_type) %>%
  summarise(nCPM = mean(nCPM, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = cell_type, values_from = nCPM, values_fill = 0)

write.csv(mat, "HPA_gene_nCPM_by_cell_type.csv", row.names = FALSE)

# ---- 5) Download/read HPA cell-type metadata to restrict to brain ----
meta_zip <- "rna_single_cell_type_cell_types.tsv.zip"
meta_url <- "https://www.proteinatlas.org/download/tsv/rna_single_cell_type_cell_types.tsv.zip"

if (!file.exists(meta_zip)) download.file(meta_url, meta_zip, mode = "wb")
ct_meta <- read.delim(unz(meta_zip, "rna_single_cell_type_cell_types.tsv"), sep = "\t", check.names = FALSE)

if (!all(c("Cell type", "Cell type class") %in% names(ct_meta))) {
  stop("Cell type metadata missing expected columns. Run: print(names(ct_meta))")
}

brain_ct <- ct_meta %>%
  filter(`Cell type class` %in% c("neuronal cells", "glial cells")) %>%
  pull(`Cell type`) %>%
  unique()

# Exclude retina/eye-related types
exclude_pat <- "retina|retinal|photoreceptor|mueller|müller|pigmented epithelial|cone|rod|amacrine|bipolar|ganglion|horizontal"
brain_ct <- brain_ct[!grepl(exclude_pat, brain_ct, ignore.case = TRUE)]

brain_cols <- intersect(brain_ct, colnames(mat))
if (length(brain_cols) == 0) stop("No brain columns matched. Check mat colnames vs ct_meta$`Cell type`.")

mat_brain <- mat %>% select(gene_symbol, all_of(brain_cols))

# ---- 6) Mean nCPM per brain cell type across your gene set ----
X <- mat_brain %>%
  select(-gene_symbol) %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

score_mean <- colMeans(X, na.rm = TRUE)

df_top30 <- tibble(
  cell_type = names(score_mean),
  mean_nCPM = as.numeric(score_mean)
) %>%
  arrange(desc(mean_nCPM)) %>%
  slice_head(n = min(30, length(score_mean)))

write.csv(df_top30, "HPA_brain_top30_celltypes_mean_nCPM.csv", row.names = FALSE)

# ---- 7) Plot ----
df_top30 <- df_top30 %>%
  mutate(cell_type = factor(cell_type, levels = rev(cell_type)))

ggplot(df_top30, aes(x = cell_type, y = mean_nCPM)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Top 30 brain cell types by mean nCPM (HPA single cell type)",
    x = NULL,
    y = "Mean nCPM across genes"
  ) +
  theme_bw(base_size = 11)
