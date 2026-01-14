## =========================================================
## PAR–Circadian Axis (ACC) — One-Stop Script (PNG + PDF)
## ---------------------------------------------------------
## End-to-end:
## 1) Read updated "PAR-binding list.csv" (614 / 275 / 327 columns)
## 2) Read GTEx v10 gene median TPM → define "brain-detected" (TPM ≥ 1 in any brain region)
## 3) Compare counts: brain-detected 438 vs motif 275 vs PAR-binding 327  (PNG + PDF)
## 4) Read GWAS Catalog bulk TSV (no API), keep ACC-relevant traits (FILTER BEFORE UNNEST)
## 5) Build Main Top-10 ACC chart with THREE bars per trait (438 vs 275 vs 327) (PNG + PDF)
## 6) Optional: AD + PD subtrait charts (auto-top) (PNG + PDF)
## 7) Optional: single multi-page PDF containing all plots
## 8) Optional: Majority test plot if ligases_traits.csv exists (PNG + PDF)
## =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
  library(janitor)
  library(stringr)
  library(forcats)
})

## ------------------ FILE PATHS (EDIT THESE) ------------------
par_csv       <- "PAR-binding list.csv"
gct_med       <- "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"
gwas_bulk_tsv <- "gwas_catalog_v1.0.2-associations_e115_r2025-09-29.tsv"
# download from: https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/

## ------------------ OUTPUT FILES ------------------
out_compare_png <- "Chart_Compare_438_vs_275_vs_327.png"
out_main10_png  <- "Chart_ACC_Main10_438_275_327.png"
out_ad_png      <- "Chart_ACC_AD_subtraits_438_275_327.png"
out_pd_png      <- "Chart_ACC_PD_subtraits_438_275_327.png"

out_compare_pdf <- "Chart_Compare_438_vs_275_vs_327.pdf"
out_main10_pdf  <- "Chart_ACC_Main10_438_275_327.pdf"
out_ad_pdf      <- "Chart_ACC_AD_subtraits_438_275_327.pdf"
out_pd_pdf      <- "Chart_ACC_PD_subtraits_438_275_327.pdf"

# OPTIONAL: one multi-page PDF containing all plots
out_all_pdf     <- "ACC_All_Charts_438_275_327.pdf"

# OPTIONAL: majority test output
out_major_png   <- "Fig3_Majority_PARbinding.png"
out_major_pdf   <- "Fig3_Majority_PARbinding.pdf"

## ------------------ SETTINGS ------------------
brain_detect_threshold <- 1  # median TPM ≥ 1 in any brain region
aliases <- c("PARK2" = "PRKN")  # extend if needed

# ACC-relevant GWAS trait filters
pat_circ <- "(?i)\\b(circadian|chronotype|morningness|eveningness|sleep|insomnia|melatonin|rest[- ]?activity)\\b"
pat_neuro <- paste0(
  "(?i)\\b(",
  paste(c(
    "alzheimer","parkinson","lewy","huntington",
    "frontotemporal","als(\\b|\\W|\\-)|amyotrophic lateral sclerosis",
    "progressive supranuclear palsy","corticobasal",
    "dementia","cognitive","memory",
    "ataxia","spon.*cerebellar ataxia","sca\\d+",
    "tremor","dystonia","stroke","ischemi","intracerebral hemorrhage"
  ), collapse="|"),
  ")\\b"
)

# Main Top-10 labels (exactly as your screenshot)
main_traits <- c(
  "Cognitive Performance","AD","Insomnia","Circadian Rhythm","Stroke",
  "PD","Age-Related Cognitive Decline","ALS","FTD","HD"
)

# How many AD/PD subtraits to plot (auto-top)
n_subtraits_plot <- 12

# Numerical stabilizers
eps <- 1e-12

## =========================================================
## PRECHECKS
## =========================================================
stopifnot(file.exists(par_csv))
stopifnot(file.exists(gct_med))
stopifnot(file.exists(gwas_bulk_tsv))

## =========================================================
## HELPERS
## =========================================================

safe_ggsave_pdf <- function(filename, plot, width, height) {
  if (requireNamespace("Cairo", quietly = TRUE)) {
    ggplot2::ggsave(filename, plot, width = width, height = height, device = Cairo::cairo_pdf)
  } else {
    ggplot2::ggsave(filename, plot, width = width, height = height, device = "pdf")
  }
}

clean_gene_vector <- function(df, col) {
  df %>%
    transmute(gene = .data[[col]]) %>%
    mutate(gene = as.character(gene)) %>%
    filter(!is.na(gene), gene != "",
           !str_detect(gene, "^[0-9]{1,2}-[A-Za-z]{3}$")) %>% # drop Excel date-y strings
    distinct(gene) %>%
    pull(gene)
}

split_multi <- function(x) {
  if (is.na(x) || x == "") return(character(0))
  str_split(x, "[,;]")[[1]] |>
    str_trim() |>
    discard(~ .x %in% c("", "NR"))
}

classify_main <- function(txt) {
  t <- tolower(txt)
  case_when(
    str_detect(t, "alzheimer|\\bad\\b") ~ "AD",
    str_detect(t, "parkinson|\\bpd\\b") ~ "PD",
    str_detect(t, "amyotrophic lateral sclerosis|\\bals\\b") ~ "ALS",
    str_detect(t, "frontotemporal") ~ "FTD",
    str_detect(t, "huntington") ~ "HD",
    str_detect(t, "stroke|ischemi|intracerebral hemorrhage|lacunar") ~ "Stroke",
    str_detect(t, "insomnia|sleep apnea|sleep duration|sleep quality|night sleep|long sleep|short sleep|periodic limb|sleep") ~ "Insomnia",
    str_detect(t, "circadian|chronotype|morningness|eveningness|rest[- ]?activity|melatonin") ~ "Circadian Rhythm",
    str_detect(t, "age[- ]?related cognitive decline|accelerated cognitive decline|cognitive decline") ~ "Age-Related Cognitive Decline",
    str_detect(t, "cognitive performance|general cognitive ability|cognitive function|baseline memory|processing speed|numerical cognitive|memory") ~ "Cognitive Performance",
    TRUE ~ NA_character_
  )
}

# --- AD/PD sublabels (keeps meaningful phrase) ---
tc <- function(x) stringr::str_to_title(x)
trim_words <- function(x, n = 6) {
  w <- str_split(str_squish(x), "\\s+")[[1]]
  tc(paste(w[seq_len(min(length(w), n))], collapse = " "))
}
make_ad_sublabel <- function(trait) {
  t <- tolower(trait)
  if (!str_detect(t, "alzheimer")) return(NA_character_)
  t <- str_replace(t, "alzheimer'?s?\\s+(disease|dementia)?", "")
  t <- str_replace_all(t, "^\\s*(and|or|of|in|with|on|vs|,|:)\\s*", "")
  t <- str_replace_all(t, "\\s+", " ")
  if (nchar(str_squish(t)) == 0) "AD (Unspecified)" else paste0("AD: ", trim_words(t, 6))
}
make_pd_sublabel <- function(trait) {
  t <- tolower(trait)
  if (!str_detect(t, "parkinson")) return(NA_character_)
  t <- str_replace(t, "parkinson'?s?\\s+(disease)?", "")
  t <- str_replace_all(t, "^\\s*(and|or|of|in|with|on|vs|,|:)\\s*", "")
  t <- str_replace_all(t, "\\s+", " ")
  if (nchar(str_squish(t)) == 0) "PD (Unspecified)" else paste0("PD: ", trim_words(t, 6))
}

# Shared bar order (legend + dodge) to match your screenshot
.set_levels <- c("Motif 275", "PAR-binding 327", "Brain-detected 438")

plot_three_bars <- function(traits_df, labels, title, out_png, out_pdf,
                            base_size = 9, width = 9) {
  
  plot_grid <- tidyr::expand_grid(
    trait_label = labels,
    set = factor(.set_levels, levels = .set_levels)
  ) %>%
    left_join(traits_df, by = c("trait_label","set")) %>%
    mutate(n_genes = coalesce(n_genes, 0L))
  
  # order by total (smallest->largest) so after coord_flip the largest is at the top
  trait_order <- plot_grid %>%
    group_by(trait_label) %>%
    summarise(total = sum(n_genes), .groups = "drop") %>%
    arrange(total) %>%
    pull(trait_label)
  
  plot_grid <- plot_grid %>%
    mutate(
      trait_label = factor(trait_label, levels = trait_order),
      set = factor(set, levels = .set_levels)
    )
  
  h <- max(4, 0.45 * length(labels) + 2)
  
  p <- ggplot(plot_grid, aes(x = trait_label, y = n_genes, fill = set)) +
    geom_col(position = position_dodge2(width = 0.75, preserve = "single"), width = 0.65) +
    coord_flip() +
    labs(title = title, x = "Trait", y = "Number of associated E3 ligases", fill = NULL) +
    scale_fill_brewer(palette = "Set2", breaks = .set_levels) +
    theme_bw(base_size = base_size) +
    theme(
      legend.position = "top",
      axis.text.y = element_text(size = base_size - 1)
    )
  
  ggsave(out_png, p, width = width, height = h, dpi = 300)
  safe_ggsave_pdf(out_pdf, p, width = width, height = h)
  
  message("Saved PNG: ", out_png)
  message("Saved PDF: ", out_pdf)
  invisible(p)
}

plot_compare_counts <- function(n_438, n_275, n_327, out_png, out_pdf) {
  cmp <- tibble(
    set   = factor(c("Brain-detected (438)", "Motif set (275)", "PAR-binding (327)"),
                   levels = c("Brain-detected (438)", "Motif set (275)", "PAR-binding (327)")),
    count = c(n_438, n_275, n_327)
  )
  
  p <- ggplot(cmp, aes(x = set, y = count, fill = set)) +
    geom_col(width = 0.6) +
    coord_flip() +
    labs(title = "Comparison: 438 vs 275 vs 327", x = NULL, y = "Gene count") +
    scale_fill_brewer(palette = "Set2", guide = "none") +
    theme_bw(base_size = 11)
  
  ggsave(out_png, p, width = 6.2, height = 3.8, dpi = 300)
  safe_ggsave_pdf(out_pdf, p, width = 6.2, height = 3.8)
  
  message("Saved PNG: ", out_png)
  message("Saved PDF: ", out_pdf)
  invisible(p)
}

## =========================================================
## 1) READ PAR CSV → get 614 / 275 / 327
## =========================================================
par_raw <- readr::read_csv(par_csv, show_col_types = FALSE) %>% clean_names()
nm <- names(par_raw)

# Expected file pattern: first column = 614; x2 = 275; x5 = 327
col_614 <- nm[1]
col_275 <- if ("x2" %in% nm) "x2" else nm[min(2, length(nm))]
col_327 <- if ("x5" %in% nm) "x5" else nm[min(5, length(nm))]

stopifnot(col_614 %in% nm, col_275 %in% nm, col_327 %in% nm)

genes_614 <- clean_gene_vector(par_raw, col_614)
genes_275 <- clean_gene_vector(par_raw, col_275)
genes_327 <- clean_gene_vector(par_raw, col_327)

n_614 <- length(genes_614)
n_275 <- length(genes_275)
n_327 <- length(genes_327)

message("Counts — 614: ", n_614, " | 275: ", n_275, " | 327: ", n_327)

## =========================================================
## 2) GTEx v10 median TPM → brain-detected (from 614 list)
## =========================================================
gct <- data.table::fread(gct_med, skip = 2)
setnames(gct, old = names(gct)[1:2], new = c("gene_id","gene_name"))

tissues <- setdiff(names(gct), c("gene_id","gene_name"))

# Robust brain column detection (handles Brain_... and Brain - ...)
brain_cols <- tissues[
  grepl("^Brain[_ -]", tissues) |
    grepl("^Spinal[_ ]cord", tissues, ignore.case = TRUE) |
    grepl("Spinal[_ ]cord", tissues, ignore.case = TRUE) |
    grepl("Brain.*Spinal", tissues, ignore.case = TRUE)
]

if (length(brain_cols) == 0) {
  message("Example GTEx columns:"); print(head(tissues, 30))
  stop("No brain columns detected in GTEx median TPM file. Check column naming format.")
}

brain_detect_tbl <- function(gene_vec, df, brain_columns, thr = 1) {
  sub <- df[df$gene_name %in% gene_vec, c("gene_name", brain_columns), with = FALSE]
  if (nrow(sub) == 0) return(tibble(gene = character(), brain_detected = logical()))
  mat <- as.matrix(sub[, brain_columns, with = FALSE]); mat[is.na(mat)] <- 0
  tibble(
    gene = sub$gene_name,
    brain_detected = apply(mat, 1, max, na.rm = TRUE) >= thr
  )
}

bd_614 <- brain_detect_tbl(genes_614, gct, brain_cols, brain_detect_threshold)
genes_438 <- bd_614 %>% filter(brain_detected) %>% pull(gene)
n_438 <- length(genes_438)

message("Brain-detected from 614 — 438: ", n_438)

## =========================================================
## 3) Comparison chart — 438 vs 275 vs 327 (PNG + PDF)
## =========================================================
p_compare <- plot_compare_counts(
  n_438 = n_438,
  n_275 = n_275,
  n_327 = n_327,
  out_png = out_compare_png,
  out_pdf = out_compare_pdf
)

## =========================================================
## 4) GWAS bulk TSV → ACC-relevant associations (gene-level)
##     KEY FIX: FILTER TRAITS BEFORE unnest() to avoid massive expansion
## =========================================================
gwas <- fread(gwas_bulk_tsv, sep = "\t", header = TRUE, quote = "", fill = TRUE) |>
  as_tibble() |>
  clean_names()

# find key columns robustly
col_trait  <- names(gwas)[grepl("^disease.?trait$", names(gwas))][1]
col_report <- names(gwas)[grepl("^reported_gene", names(gwas))][1]
col_mapped <- names(gwas)[grepl("^mapped_gene",  names(gwas))][1]
stopifnot(!is.na(col_trait), !is.na(col_report))
if (is.na(col_mapped)) col_mapped <- NA_character_

# Pre-filter to ACC traits BEFORE splitting/unnesting
gwas_pre <- gwas |>
  transmute(
    trait   = .data[[col_trait]],
    rep_raw = .data[[col_report]],
    map_raw = if (!is.na(col_mapped)) .data[[col_mapped]] else NA_character_
  ) |>
  filter(!is.na(trait), trait != "") |>
  filter(str_detect(trait, pat_circ) | str_detect(trait, pat_neuro))

# Expand to association × gene using union(reported, mapped)
gwas_tmp <- gwas_pre |>
  mutate(
    rep_genes = purrr::map(rep_raw, split_multi),
    map_genes = purrr::map(map_raw, split_multi),
    all_genes = purrr::map2(rep_genes, map_genes, ~ unique(c(.x, .y)))
  ) |>
  select(trait, all_genes)

gwas_long <- tibble(
  trait = rep(gwas_tmp$trait, lengths(gwas_tmp$all_genes)),
  gene  = unlist(gwas_tmp$all_genes, use.names = FALSE)
) |>
  filter(!is.na(gene), gene != "")


# Alias harmonization (fast; avoids if_else strict evaluation)
idx <- match(gwas_long$gene, names(aliases))
hit <- !is.na(idx)
gwas_long$gene[hit] <- unname(aliases)[idx[hit]]

# Assign umbrella phenotype
gwas_acc <- gwas_long |>
  mutate(main = classify_main(trait)) |>
  filter(!is.na(main))

## =========================================================
## 5) MAIN Top-10 ACC chart (three bars per trait)
##    Counts = UNIQUE genes per umbrella per gene set
## =========================================================
count_main <- function(df, genes_set, set_label) {
  df %>%
    filter(gene %in% genes_set) %>%
    group_by(main) %>%
    summarise(n_genes = n_distinct(gene), .groups = "drop") %>%
    transmute(trait_label = main, set = set_label, n_genes = n_genes)
}

traits_main <- bind_rows(
  count_main(gwas_acc, genes_275, "Motif 275"),
  count_main(gwas_acc, genes_327, "PAR-binding 327"),
  count_main(gwas_acc, genes_438, "Brain-detected 438")
)

p_main10 <- plot_three_bars(
  traits_df = traits_main,
  labels    = main_traits,
  title     = "Top 10 ACC-Relevant Traits: 438 vs 275 vs 327",
  out_png   = out_main10_png,
  out_pdf   = out_main10_pdf
)

## =========================================================
## 7) OPTIONAL: one multi-page PDF containing all plots
## =========================================================
if (!is.null(out_all_pdf) && nzchar(out_all_pdf)) {
  message("Writing multi-page PDF: ", out_all_pdf)
  pdf(out_all_pdf, width = 11, height = 8.5)
  print(p_compare)
  print(p_main10)
  if (exists("p_ad")) print(p_ad)
  if (exists("p_pd")) print(p_pd)
  dev.off()
}

## =========================================================
## 8) OPTIONAL: Majority test figure (runs only if ligases_traits.csv exists)
## =========================================================
if (file.exists("ligases_traits.csv")) {
  
  suppressPackageStartupMessages({
    library(binom)
    library(scales)
  })
  
  df <- readr::read_csv("ligases_traits.csv", show_col_types = FALSE)
  
  # Universe = brain-detected background
  bg <- df %>% filter(brain_detected)
  
  TRAITS <- c("Cognitive_Performance","AD","Insomnia","Circadian_Rhythm",
              "Stroke","PD","Age_Related_Cognitive_Decline","ALS","FTD","HD")
  
  maj_tbl <- purrr::map_dfr(TRAITS, function(t){
    sub <- bg %>% filter(.data[[t]])
    n <- nrow(sub)
    k <- sum(sub$par_binding_curated, na.rm = TRUE)
    if (n > 0) {
      ci <- binom::binom.confint(k, n, methods = "wilson")
      p  <- binom.test(k, n, p = 0.5, alternative = "greater")$p.value
      tibble(Trait=t, k=k, n=n, prop=k/n, lcl=ci$lower, ucl=ci$upper, p=p)
    } else {
      tibble(Trait=t, k=0, n=0, prop=NA_real_, lcl=NA_real_, ucl=NA_real_, p=NA_real_)
    }
  }) %>%
    mutate(
      Trait = factor(Trait, levels = TRAITS),
      padj  = p.adjust(p, method="BH"),
      lab   = sprintf("%d/%d (%.0f%%), p=%.3g", k, n, 100*prop, p)
    )
  
  p_majority <- ggplot(maj_tbl, aes(x=prop, y=fct_reorder(Trait, prop))) +
    geom_vline(xintercept = 0.5, linetype="dashed") +
    geom_errorbarh(aes(xmin=lcl, xmax=ucl), height=0.2) +
    geom_point(size=2) +
    geom_text(aes(x=pmin(1, ucl + 0.05), label=lab), hjust=0, size=3) +
    coord_cartesian(xlim=c(0,1.1)) +
    scale_x_continuous(labels=scales::percent_format(accuracy=1)) +
    labs(
      title="Majority test: fraction of trait-linked ligases that are PAR-binding",
      subtitle="Points = estimates; bars = Wilson 95% CI; dashed line = 50% threshold; one-sided exact binomial test (p)",
      x="PAR-binding fraction among trait-linked ligases", y=NULL
    ) +
    theme_classic(base_size = 11)
  
  ggsave(out_major_png, p_majority, width=8, height=5, dpi=300)
  safe_ggsave_pdf(out_major_pdf, p_majority, width=8, height=5)
  
  message("Saved majority PNG: ", out_major_png)
  message("Saved majority PDF: ", out_major_pdf)
  
} else {
  message("Skipping majority test: ligases_traits.csv not found in working directory.")
}

message("DONE.")
