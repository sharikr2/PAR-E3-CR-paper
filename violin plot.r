# ===============================
# Figure 2 — "Normal" (NOT flipped), 3 separate bucket images (GTEx v10)
# ===============================

library(data.table)
library(dplyr)
library(tidyr)
library(stringr)
library(readr)
library(janitor)
library(ggplot2)

# ---------- EDIT THESE PATHS ----------
tpm_gct <- "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz"             # 2.1 GB sample-level TPM
sattr   <- "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt"
csv_614 <- NULL   # e.g., "your_614_table.csv"  or leave NULL to skip filtering

# ---------- PICK GENES (12 total as suggested) ----------
genes_neuro  <- c("PRKN","STUB1","RNF146","RNF182")
genes_clock  <- c("FBXL3","FBXW11","BTRC","MDM2")
genes_repair <- c("BRCA1","RNF8","RNF168","RAD18")
genes_all    <- c(genes_neuro, genes_clock, genes_repair)

# ---------- 0) (Optional) restrict to your 614 list ----------
if (!is.null(csv_614)) {
  first_col <- names(read_csv(csv_614, n_max = 0, show_col_types = FALSE))[1]
  lig614 <- read_csv(csv_614, col_types = cols(.default="c")) |>
    select(all_of(first_col)) |>
    clean_names() |>
    rename(symbol = 1) |>
    mutate(symbol = str_trim(symbol)) |>
    filter(!is.na(symbol), symbol != "",
           !str_detect(symbol, "^[0-9]{1,2}-[A-Za-z]{3}$")) |>
    distinct(symbol)
  
  genes_all <- intersect(genes_all, lig614$symbol)
  if (length(genes_all) == 0) stop("None of the selected genes are in the 614 list.")
}

# ---------- 1) Load Sample Attributes robustly ----------
sa_raw <- fread(sattr) |> as_tibble()
sa <- sa_raw |> clean_names()

sid_col <- dplyr::case_when(
  "sampid" %in% names(sa) ~ "sampid",
  any(grepl("^sample_?id$", names(sa))) ~ names(sa)[grepl("^sample_?id$", names(sa))][1],
  TRUE ~ NA_character_
)
tis_detail_col <- dplyr::case_when(
  "smtsd" %in% names(sa) ~ "smtsd",
  "smts"  %in% names(sa) ~ "smts",
  any(grepl("tissue", names(sa))) ~ names(sa)[grepl("tissue", names(sa))][1],
  TRUE ~ NA_character_
)
if (is.na(sid_col) || is.na(tis_detail_col)) {
  stop("Could not find sample/tissue columns in sample attributes.\nFound columns:\n",
       paste(names(sa_raw), collapse=", "))
}

sa_map <- sa |>
  transmute(SAMPID = .data[[sid_col]],
            SMTSD  = .data[[tis_detail_col]])

# Identify brain tissues dynamically
brain_keep <- sort(unique(sa_map$SMTSD[grepl("^Brain\\s*-", sa_map$SMTSD) |
                                         grepl("^Spinal cord", sa_map$SMTSD, ignore.case = TRUE)]))
if (length(brain_keep) == 0) stop("No brain tissues detected in SampleAttributes SMTSD column.")

sa_brain <- sa_map |> filter(SMTSD %in% brain_keep)

# ---------- 2) Peek TPM GCT header & choose columns ----------
hdr <- fread(tpm_gct, skip = 2, nrows = 0)
all_cols <- names(hdr)
gene_id_col   <- all_cols[1]
gene_name_col <- all_cols[2]
sample_cols   <- all_cols[-c(1,2)]

keep_samples <- intersect(sample_cols, sa_brain$SAMPID)
if (length(keep_samples) == 0) stop("No overlap between TPM columns and brain sample IDs.")

# ---------- 3) Read only needed columns ----------
dt <- fread(tpm_gct, skip = 2, select = c(gene_id_col, gene_name_col, keep_samples))

dt_sub <- dt[get(gene_name_col) %in% genes_all]
if (nrow(dt_sub) == 0) stop("None of the selected genes were found in gene_tpm.gct.gz.")
missing <- setdiff(genes_all, unique(dt_sub[[gene_name_col]]))
if (length(missing) > 0) message("Warning: not found in TPM file: ", paste(missing, collapse=", "))

# ---------- 4) Long format & join tissues ----------
long <- melt(
  dt_sub,
  id.vars = c(gene_id_col, gene_name_col),
  variable.name = "SAMPID",
  value.name = "TPM"
) |>
  as_tibble() |>
  rename(GENE = all_of(gene_name_col)) |>
  left_join(sa_brain, by = "SAMPID") |>
  filter(!is.na(SMTSD))

# Orders
bucket_levels <- c("Circadian", "DNA repair", "Neurodegeneration")
gene_order <- c(
  "BTRC","FBXL3","FBXW11","MDM2",
  "BRCA1","RAD18","RNF168","RNF8",
  "RNF146","RNF182","STUB1","PRKN"
)

long <- long |>
  mutate(
    SMTSD = factor(SMTSD, levels = brain_keep),
    bucket = case_when(
      GENE %in% genes_neuro  ~ "Neurodegeneration",
      GENE %in% genes_clock  ~ "Circadian",
      GENE %in% genes_repair ~ "DNA repair",
      TRUE ~ "Other"
    ),
    bucket = factor(bucket, levels = bucket_levels),
    GENE   = factor(GENE, levels = gene_order)
  )

# ---------- 2 colors per bucket (fill + median point) ----------
bucket_fill <- c(
  "Circadian"         = "#CFE4F6",  # light blue
  "DNA repair"        = "#F7D4C4",  # light orange
  "Neurodegeneration" = "#E6D7F2"  # light green
)
bucket_point <- c(
  "Circadian"         = "#0072B2",  # dark blue
  "DNA repair"        = "#D55E00",  # dark orange
  "Neurodegeneration" = "#6A3D9A"   # dark green
)

# ---------- Make ONE bucket plot (normal orientation) ----------
make_bucket_plot <- function(bucket_name, ncol = 4) {
  ggplot(filter(long, bucket == bucket_name),
         aes(x = SMTSD, y = TPM)) +
    geom_violin(
      trim = FALSE,
      fill = bucket_fill[[bucket_name]],
      color = "grey45",
      linewidth = 0.3
    ) +
    stat_summary(
      fun = median,
      geom = "point",
      size = 1.6,
      color = bucket_point[[bucket_name]]
    ) +
    scale_y_continuous(trans = "log1p") +
    labs(
      title = paste0("Representative E3-ligase expression across GTEx brain regions (", bucket_name, ")"),
      x = NULL, y = "TPM (log1p)"
    ) +
    facet_wrap(~ GENE, ncol = ncol, scales = "free_y") +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey92", color = "grey70"),
      strip.text = element_text(face = "bold")
    )
}

# ---------- Build + save 3 separate images ----------
p_circ   <- make_bucket_plot("Circadian", ncol = 4)
p_repair <- make_bucket_plot("DNA repair", ncol = 4)
p_neuro  <- make_bucket_plot("Neurodegeneration", ncol = 4)

ggsave("Figure2A_Circadian_normal.png",         p_circ,   width = 15, height = 4.8, dpi = 300)
ggsave("Figure2B_DNArepair_normal.png",         p_repair, width = 15, height = 4.8, dpi = 300)
ggsave("Figure2C_Neurodegeneration_normal.png", p_neuro,  width = 15, height = 4.8, dpi = 300)

print(p_circ)
print(p_repair)
print(p_neuro)
