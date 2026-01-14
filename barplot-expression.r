# ==========================
# Fig 1A: Two-panel tissue bars
# ==========================
install.packages(c("data.table","tidyverse","janitor","stringr","gridExtra"))
library(data.table)
library(tidyverse)
library(janitor)
library(stringr)
library(gridExtra)

# ---- paths ----
par_csv  <- "PAR-binding list.csv"
gct_file <- "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"

# ---- 1) Read 614 genes from first column of CSV ----
raw <- readr::read_csv(par_csv, show_col_types = FALSE) |> clean_names()
col_614 <- names(raw)[1]

genes_614 <- raw |>
  transmute(gene = .data[[col_614]]) |>
  mutate(gene = as.character(gene)) |>
  filter(!is.na(gene), gene != "", !str_detect(gene, "^[0-9]{1,2}-[A-Za-z]{3}$")) |>
  distinct(gene) |>
  pull(gene)

cat("genes_614:", length(genes_614), "\n")

# ---- 2) Load GTEx v10 median TPM GCT ----
gct <- fread(gct_file, skip = 2)
setnames(gct, old = names(gct)[1:2], new = c("gene_id","gene_name"))

tissue_cols <- setdiff(names(gct), c("gene_id","gene_name"))

# ---- 3) Subset to 614 genes ----
gct_sub <- gct |> as_tibble() |> filter(gene_name %in% genes_614)
cat("Matched genes in GTEx:", nrow(gct_sub), "\n")
stopifnot(nrow(gct_sub) > 0)

# ---- 4) Build summary_all (per tissue) ----
summary_all <- gct_sub |>
  pivot_longer(cols = all_of(tissue_cols), names_to = "tissue", values_to = "tpm") |>
  mutate(
    tpm = as.numeric(tpm),
    tissue_label = str_replace_all(tissue, "_", " ")
  ) |>
  group_by(tissue_label) |>
  summarise(
    median_of_medians = median(tpm, na.rm = TRUE),
    detection_rate = mean(tpm >= 1, na.rm = TRUE),
    .groups = "drop"
  )

# Order tissues by median TPM low->high (same order used in both panels)
ord <- summary_all |> arrange(median_of_medians) |> pull(tissue_label)

# ---- 5) Left panel: Median TPM ----
p_tpm <- summary_all |>
  mutate(tissue_label = factor(tissue_label, levels = ord)) |>
  ggplot(aes(x = median_of_medians, y = tissue_label)) +
  geom_col(fill = "grey35") +
  geom_text(aes(label = round(median_of_medians, 1)), hjust = -0.12, size = 2.6) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Median TPM (614 E3 ligases)", x = "Median TPM", y = NULL) +
  theme_bw(base_size = 10)

# ---- 6) Right panel: Detection rate ----
p_det <- summary_all |>
  mutate(tissue_label = factor(tissue_label, levels = ord)) |>
  ggplot(aes(x = detection_rate * 100, y = tissue_label)) +
  geom_col(fill = "#5AA9E6") +
  geom_text(aes(label = paste0(round(detection_rate * 100), "%")), hjust = -0.12, size = 2.6) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Detection rate (≥ 1 TPM)", x = "% of 614 genes", y = NULL) +
  theme_bw(base_size = 10)


# ---- 7) Combine and save ----
combined <- gridExtra::arrangeGrob(p_tpm, p_det, ncol = 2)

ggsave("Fig1A_TPM_and_Detection.png", combined, width = 16, height = 10, dpi = 300)

# Optional PDF too:
ggsave("Fig1A_TPM_and_Detection.pdf", combined, width = 16, height = 10)

# Show in RStudio
grid::grid.newpage(); grid::grid.draw(combined)
