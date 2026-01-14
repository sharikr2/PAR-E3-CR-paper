# ===============================================
# Brain-only heatmap — ordered by expression (GTEx v10 median TPM)
# ===============================================
install.packages(c("data.table","dplyr","tidyr","stringr","janitor","readr","pheatmap"))

library(data.table)
library(dplyr)
library(tidyr)
library(stringr)
library(janitor)
library(readr)
library(pheatmap)

# -------- paths (EDIT THESE) --------
csv_614  <- "PAR-binding list.csv"  # first column = 614 E3 ligase symbols
gct_med  <- "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"
out_dir  <- "gtex_v10_brain_heatmap-483-final-pdf"
dir.create(out_dir, showWarnings = FALSE)

# -------- controls --------
top_n     <- 483      # set 614 to show all genes (will be dense)
tpm_floor <- 0.1     # small floor before log to avoid log(0)

# -------- 1) read ONLY first column; clean --------
first_col <- names(readr::read_csv(csv_614, n_max = 0, show_col_types = FALSE))[1]
genes_614 <- readr::read_csv(csv_614, col_types = cols(.default = "c")) |>
  select(all_of(first_col)) |>
  clean_names() |>
  rename(symbol = 1) |>
  mutate(symbol = str_trim(symbol)) |>
  filter(!is.na(symbol), symbol != "") |>
  # remove date-like junk (e.g., "1-Mar")
  filter(!str_detect(symbol, "^[0-9]{1,2}-[A-Za-z]{3}$")) |>
  distinct(symbol)

message("614 column → cleaned unique symbols: ", nrow(genes_614))

# -------- 2) load GTEx v10 median TPM (GCT) --------
gct <- data.table::fread(gct_med, skip = 2)
setnames(gct, old = names(gct)[1:2], new = c("gene_id","gene_name"))

# keep only your genes
gct_614 <- gct |> semi_join(genes_614, by = c("gene_name" = "symbol"))
message("Matched in median TPM file: ", nrow(gct_614), " / ", nrow(genes_614))

# -------- 3) long format; auto-detect ALL brain tissues --------
expr_long <- gct_614 |>
  pivot_longer(cols = -c(gene_id, gene_name),
               names_to = "tissue",
               values_to = "median_tpm") |>
  mutate(median_tpm = as.numeric(median_tpm))

all_tissues <- sort(unique(expr_long$tissue))

# detect Brain_* and Spinal cord (v10 uses underscores)
brain_detect   <- grepl("^Brain_", all_tissues)
spinal_detect  <- grepl("^Brain_Spinal|^Spinal_cord", all_tissues, ignore.case = TRUE)
brain_tissues  <- all_tissues[ brain_detect | spinal_detect ]
if (length(brain_tissues) == 0) {
  stop("No brain tissues detected. Inspect names with: sort(unique(expr_long$tissue))")
}

# -------- 4) compute brain-enrichment and select genes --------
gene_brain_mean <- expr_long |>
  filter(tissue %in% brain_tissues) |>
  group_by(gene_name) |>
  summarise(mean_brain = mean(median_tpm, na.rm = TRUE), .groups="drop")

gene_non_mean <- expr_long |>
  filter(!tissue %in% brain_tissues) |>
  group_by(gene_name) |>
  summarise(mean_non  = mean(median_tpm, na.rm = TRUE), .groups="drop")

enrich <- gene_brain_mean |>
  left_join(gene_non_mean, by="gene_name") |>
  mutate(mean_non = ifelse(is.na(mean_non) | mean_non==0, 1e-6, mean_non),
         brain_enrichment = (mean_brain + 1e-6) / mean_non) |>
  arrange(desc(brain_enrichment))

top_genes <- head(enrich$gene_name, min(top_n, nrow(enrich)))

# -------- 5) build genes × brain-tissues matrix (keep ALL brain columns) --------
mat <- expr_long |>
  filter(gene_name %in% top_genes, tissue %in% brain_tissues) |>
  select(gene_name, tissue, median_tpm) |>
  pivot_wider(names_from = tissue, values_from = median_tpm, values_fill = 0) |>
  tibble::column_to_rownames("gene_name") |>
  as.matrix()

# -------- 6) ORDER brain columns by overall expression (highest to the RIGHT) --------
# rank by median raw TPM across the selected genes (robust)
tissue_score <- apply(mat, 2, median, na.rm = TRUE)
ord <- order(tissue_score, decreasing = FALSE)   # lowest → highest
mat <- mat[, ord, drop = FALSE]

# -------- 7) transform: log2 + row z-score (relative pattern across brain) --------
mat_log <- log2(mat + tpm_floor)
mat_z   <- t(scale(t(mat_log)))
mat_z[!is.finite(mat_z)] <- 0

# -------- 8) pretty column labels (underscores → spaces; add dash) --------
pretty_colnames <- colnames(mat_z) |>
  str_replace_all("_", " ") |>
  str_replace("^Brain ", "Brain - ") |>
  str_replace("^Spinal cord", "Spinal cord")
colnames(mat_z) <- pretty_colnames

# -------- 9) plot heatmap (fixed order, NO clustering) --------
hm_title <- paste0("Top ", length(top_genes),
                   " brain-enriched E3 ligases (GTEx v10 median TPM, row z-score)")

pheatmap(mat_z,
         cluster_rows = FALSE, cluster_cols = FALSE,
         show_rownames = FALSE, show_colnames = TRUE,
         fontsize_row = 6, fontsize_col = 10,
         main = hm_title,
         border_color = NA,
         color = colorRampPalette(c("#313695","#74add1","#ffffbf","#f46d43","#a50026"))(101))

# Save pdf/png
pdf(file.path(out_dir, "Figure1A_brain_heatmap_ordered.pdf"), width = 10, height = 10)
pheatmap(mat_z,
         cluster_rows = FALSE, cluster_cols = FALSE,
         show_rownames = FALSE, show_colnames = TRUE,
         fontsize_row = 6, fontsize_col = 10,
         main = hm_title,
         border_color = NA,
         color = colorRampPalette(c("#313695","#74add1","#ffffbf","#f46d43","#a50026"))(101))
dev.off()

png(file.path(out_dir, "Figure1B_brain_heatmap_ordered.png"), width = 1400, height = 1400, res = 150)
pheatmap(mat_z,
         cluster_rows = FALSE, cluster_cols = FALSE,
         show_rownames = FALSE, show_colnames = TRUE,
         fontsize_row = 6, fontsize_col = 10,
         main = hm_title,
         border_color = NA,
         color = colorRampPalette(c("#313695","#74add1","#ffffbf","#f46d43","#a50026"))(101))
dev.off()

message("Done. Heatmap + CSVs in: ", normalizePath(out_dir))
