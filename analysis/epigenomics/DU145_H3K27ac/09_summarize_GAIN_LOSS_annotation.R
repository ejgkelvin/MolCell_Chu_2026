#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
in_dir <- if (length(args) >= 1) args[1] else "08_peak_annotation"

gain_tsv <- file.path(in_dir, "GAIN.annot.tsv")
loss_tsv <- file.path(in_dir, "LOSS.annot.tsv")
stopifnot(file.exists(gain_tsv), file.exists(loss_tsv))

out_dir <- file.path(in_dir, "summary")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

read_ann <- function(f, label) {
  readr::read_tsv(f, show_col_types = FALSE) %>%
    mutate(
      Set = label,
      abs_dist = abs(dist_to_tss),
      region_class = factor(region_class, levels = c("PROMOTER","DISTAL"))
    )
}

is_good_gene <- function(x) {
  !(is.na(x) | x == "" | x == "." | x == "-1")
}

gain <- read_ann(gain_tsv, "GAIN")
loss <- read_ann(loss_tsv, "LOSS")
ann  <- bind_rows(gain, loss)

# -----------------------------
# Summary table
# -----------------------------
summ <- ann %>%
  group_by(Set) %>%
  summarise(
    n_peaks = n(),
    n_promoter = sum(region_class == "PROMOTER"),
    n_distal   = sum(region_class == "DISTAL"),
    frac_promoter = mean(region_class == "PROMOTER"),
    median_abs_dist = median(abs_dist, na.rm = TRUE),
    IQR25_abs_dist  = quantile(abs_dist, 0.25, na.rm = TRUE),
    IQR75_abs_dist  = quantile(abs_dist, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

write_tsv(summ, file.path(out_dir, "DU145_GAIN_LOSS_regionclass_summary.tsv"))
cat("\n[DU145] Region class summary\n")
print(summ)

# -----------------------------
# Gene lists (nearest gene_name)
# -----------------------------
make_gene_lists <- function(df, prefix) {
  df2 <- df %>% filter(is_good_gene(gene_name))

  all_genes  <- df2 %>% distinct(gene_name) %>% arrange(gene_name)
  prom_genes <- df2 %>% filter(region_class == "PROMOTER") %>% distinct(gene_name) %>% arrange(gene_name)
  dist_genes <- df2 %>% filter(region_class == "DISTAL") %>% distinct(gene_name) %>% arrange(gene_name)

  write_tsv(all_genes,  file.path(out_dir, paste0(prefix, "_nearestGenes_ALL.tsv")))
  write_tsv(prom_genes, file.path(out_dir, paste0(prefix, "_nearestGenes_PROMOTER.tsv")))
  write_tsv(dist_genes, file.path(out_dir, paste0(prefix, "_nearestGenes_DISTAL.tsv")))
}
make_gene_lists(gain, "GAIN")
make_gene_lists(loss, "LOSS")

# -----------------------------
# Plot 1: promoter vs distal fraction
# -----------------------------
bar_df <- ann %>%
  count(Set, region_class) %>%
  group_by(Set) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup()

p_bar <- ggplot(bar_df, aes(x = Set, y = frac, fill = region_class)) +
  geom_col(width = 0.75) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Fraction of peaks", fill = NULL) +
  theme_classic(base_size = 14)

ggsave(file.path(out_dir, "DU145_GAIN_LOSS_promoter_vs_distal_bar.pdf"),
       p_bar, width = 4.8, height = 3.6, units = "in")
ggsave(file.path(out_dir, "DU145_GAIN_LOSS_promoter_vs_distal_bar.png"),
       p_bar, width = 4.8, height = 3.6, units = "in", dpi = 600)

# -----------------------------
# Plot 2: |distance to nearest TSS| (log10 density)
# -----------------------------
p_dist <- ann %>%
  filter(is.finite(abs_dist), abs_dist >= 0) %>%
  ggplot(aes(x = abs_dist + 1, color = Set)) +
  geom_density(linewidth = 1.0) +
  scale_x_log10() +
  labs(x = "|distance to nearest TSS| (bp, log10)", y = "Density") +
  theme_classic(base_size = 14)

ggsave(file.path(out_dir, "DU145_GAIN_LOSS_absDist_density_log10.pdf"),
       p_dist, width = 5.4, height = 3.6, units = "in")
ggsave(file.path(out_dir, "DU145_GAIN_LOSS_absDist_density_log10.png"),
       p_dist, width = 5.4, height = 3.6, units = "in", dpi = 600)

# -----------------------------
# Table: top genes by peak count (nearest gene)
# -----------------------------
topN <- 30
top_genes <- ann %>%
  filter(is_good_gene(gene_name)) %>%
  count(Set, gene_name, sort = TRUE) %>%
  group_by(Set) %>%
  slice_head(n = topN) %>%
  ungroup()

write_tsv(top_genes, file.path(out_dir, "DU145_GAIN_LOSS_topNearestGenes_byPeakCount.tsv"))

cat("\n[OK] Wrote outputs to: ", out_dir, "\n", sep = "")
