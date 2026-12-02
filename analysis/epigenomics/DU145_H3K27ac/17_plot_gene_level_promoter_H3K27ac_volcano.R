#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(scales)
})

# -----------------------------
# Inputs
# -----------------------------
tab_file <- "09_scatter_inputs/chipSignals_DU145_H3K27ac_unionPeaks_500bp.tab"
overlap_file <- "10_gene_level_volcano/DU145_H3K27ac_500bp_windows_x_promoters.tsv"

out_stats <- "10_gene_level_volcano/DU145_gene_level_promoter_H3K27ac_stats.tsv"
out_pdf   <- "10_gene_level_volcano/DU145_gene_level_promoter_H3K27ac_volcano.pdf"
out_png   <- "10_gene_level_volcano/DU145_gene_level_promoter_H3K27ac_volcano.png"

Veh_cols   <- c("DU145_Veh_1","DU145_Veh_2","DU145_Veh_3")
Tegto_cols <- c("DU145_Tegto_1","DU145_Tegto_2","DU145_Tegto_3")

pseudocount <- 1e-3
n_highlight_up <- 8
n_highlight_down <- 4

# -----------------------------
# Read signal table
# -----------------------------
tab <- read.table(
  tab_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  comment.char = "",
  check.names = FALSE,
  sep = ""
)

cn <- colnames(tab)
cn <- sub("^#", "", cn)
cn <- gsub("[`'\"]", "", cn)
cn <- trimws(cn)
colnames(tab) <- cn

stopifnot(all(c(Veh_cols, Tegto_cols) %in% colnames(tab)))

tab <- tab %>%
  mutate(
    chr = .data[[colnames(tab)[1]]],
    start = as.integer(.data[[colnames(tab)[2]]]),
    end = as.integer(.data[[colnames(tab)[3]]]),
    window_id = paste0(chr, ":", start, "-", end)
  )

# -----------------------------
# Read overlaps
# columns:
# 1-4 from windows BED: chr start end window_id
# 5-10 from promoter BED: chr start end gene_id gene_name strand
# -----------------------------
ov <- read_tsv(overlap_file, col_names = FALSE, show_col_types = FALSE) %>%
  transmute(
    window_id = X4,
    gene_id = X8,
    gene_name = X9
  ) %>%
  distinct(window_id, gene_id, gene_name)

# remove version suffix from Ensembl ID for cleaner table
ov <- ov %>%
  mutate(gene_id = sub("\\..*$", "", gene_id))

# -----------------------------
# Join windows to genes
# -----------------------------
gene_window_df <- tab %>%
  select(window_id, all_of(Veh_cols), all_of(Tegto_cols)) %>%
  inner_join(ov, by = "window_id")

if (nrow(gene_window_df) == 0) {
  stop("No promoter-overlapping windows found after join.")
}

# -----------------------------
# Aggregate to gene-level promoter signal per replicate
# mean across all promoter-overlapping 500-bp windows for each gene
# -----------------------------
gene_rep_df <- gene_window_df %>%
  group_by(gene_id, gene_name) %>%
  summarise(
    n_windows = n_distinct(window_id),
    across(all_of(c(Veh_cols, Tegto_cols)), ~mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

# -----------------------------
# Per-gene statistics
# -----------------------------
calc_p <- function(v1, v2) {
  x <- as.numeric(v1)
  y <- as.numeric(v2)
  if (any(!is.finite(x)) || any(!is.finite(y))) return(1)
  out <- tryCatch(t.test(x, y, var.equal = FALSE)$p.value, error = function(e) 1)
  ifelse(is.finite(out), out, 1)
}

res <- gene_rep_df %>%
  rowwise() %>%
  mutate(
    Veh_mean = mean(c_across(all_of(Veh_cols)), na.rm = TRUE),
    Tegto_mean = mean(c_across(all_of(Tegto_cols)), na.rm = TRUE),
    log2FC = log2((Tegto_mean + pseudocount) / (Veh_mean + pseudocount)),
    pval = calc_p(c_across(all_of(Veh_cols)), c_across(all_of(Tegto_cols)))
  ) %>%
  ungroup() %>%
  mutate(
    padj = p.adjust(pval, method = "BH"),
    mean_signal = (Veh_mean + Tegto_mean) / 2,
    neglog10p = -log10(pmax(pval, 1e-300)),
    group = case_when(
      pval < 0.05 & log2FC > 0 ~ "Up",
      pval < 0.05 & log2FC < 0 ~ "Down",
      TRUE ~ "NS"
    )
  )

write_tsv(res, out_stats)

# -----------------------------
# Highlight top genes
# mostly up, few down
# -----------------------------
top_up <- res %>%
  filter(group == "Up") %>%
  arrange(pval, desc(log2FC), desc(n_windows)) %>%
  slice_head(n = n_highlight_up)

top_down <- res %>%
  filter(group == "Down") %>%
  arrange(pval, log2FC, desc(n_windows)) %>%
  slice_head(n = n_highlight_down)

highlight_df <- bind_rows(top_up, top_down) %>%
  distinct(gene_name, .keep_all = TRUE)

# -----------------------------
# Plot
# -----------------------------
p <- ggplot(res, aes(x = log2FC, y = neglog10p, color = group)) +
  geom_hline(yintercept = -log10(0.05), linewidth = 0.35, alpha = 0.8) +
  geom_vline(xintercept = 0, linewidth = 0.35, alpha = 0.8) +
  geom_point(size = 1.0, alpha = 0.7) +
  geom_text_repel(
    data = highlight_df,
    aes(label = gene_name),
    size = 4.2,
    box.padding = 0.35,
    point.padding = 0.2,
    segment.alpha = 0.7,
    max.overlaps = Inf,
    seed = 1
  ) +
  scale_color_manual(
    values = c("Down" = "blue", "NS" = "grey75", "Up" = "red"),
    breaks = c("Down", "NS", "Up"),
    labels = c("P<0.05, down", "not sig", "P<0.05, up"),
    name = NULL
  ) +
  labs(
    x = "Gene-level promoter H3K27ac log2FC (Tegto vs Veh)",
    y = expression(-log[10](italic(P)))
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    aspect.ratio = 1,
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7),
    axis.ticks = element_line(linewidth = 0.7, color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 14, color = "black"),
    legend.position = "none"
  )

ggsave(out_pdf, p, width = 5.2, height = 5.2, useDingbats = FALSE)
ggsave(out_png, p, width = 5.2, height = 5.2, dpi = 600)

cat("Wrote:\n")
cat("  ", out_stats, "\n")
cat("  ", out_pdf, "\n")
cat("  ", out_png, "\n")

cat("\nSummary:\n")
cat("Genes total:", nrow(res), "\n")
cat("Up (raw P<0.05):", sum(res$group == "Up"), "\n")
cat("Down (raw P<0.05):", sum(res$group == "Down"), "\n")
