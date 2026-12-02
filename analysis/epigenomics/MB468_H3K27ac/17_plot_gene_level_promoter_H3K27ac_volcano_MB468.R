#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(matrixStats)
  library(ggplot2)
  library(readr)
})

workdir <- "/home/cc452/sicinskilab/cc452/MB468_H3K27ac"
setwd(workdir)

signal_tab <- "09_scatter_inputs/chipSignals_MB468_H3K27ac_unionPeaks_500bp_CPM.tab"
map_tsv    <- "10_gene_level_volcano/MB468_H3K27ac_500bp_windows_x_promoters.tsv"

out_stats <- "10_gene_level_volcano/MB468_gene_level_promoter_H3K27ac_stats.tsv"
out_pdf   <- "10_gene_level_volcano/MB468_gene_level_promoter_H3K27ac_volcano.pdf"
out_png   <- "10_gene_level_volcano/MB468_gene_level_promoter_H3K27ac_volcano.png"

Veh_cols <- c("MB468_Veh_1", "MB468_Veh_2")
Teg_cols <- c("MB468_Tegto_1", "MB468_Tegto_2")
pseudocount <- 1e-3

# -----------------------------
# Read signal table
# -----------------------------
tab <- read.table(
  signal_tab,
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

stopifnot(all(c("chr", "start", "end") %in% colnames(tab)))
stopifnot(all(Veh_cols %in% colnames(tab)))
stopifnot(all(Teg_cols %in% colnames(tab)))

sig_df <- tab %>%
  transmute(
    region_id = paste(chr, start, end, sep = ":"),
    across(all_of(c(Veh_cols, Teg_cols)), as.numeric)
  )

# -----------------------------
# Read promoter-window overlaps
# A cols: chr start end rid
# B cols: chr start end gene_id gene_name strand
# -----------------------------
ov <- read.table(map_tsv, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
stopifnot(ncol(ov) >= 10)

colnames(ov)[1:10] <- c(
  "a_chr","a_start","a_end","region_id",
  "b_chr","b_start","b_end","gene_id","gene_name","strand"
)

gene_region <- ov %>%
  transmute(
    gene_id = gene_id,
    symbol = gene_name,
    region_id = region_id
  ) %>%
  distinct()

# -----------------------------
# Collapse windows to gene-level replicate means
# -----------------------------
gene_sig <- gene_region %>%
  inner_join(sig_df, by = "region_id") %>%
  group_by(gene_id, symbol) %>%
  summarise(
    across(all_of(c(Veh_cols, Teg_cols)), ~ mean(.x, na.rm = TRUE)),
    n_promoter_windows = n(),
    .groups = "drop"
  )

Veh_mat <- as.matrix(gene_sig[, Veh_cols, drop = FALSE])
Teg_mat <- as.matrix(gene_sig[, Teg_cols, drop = FALSE])

storage.mode(Veh_mat) <- "numeric"
storage.mode(Teg_mat) <- "numeric"

Veh_mean <- rowMeans(Veh_mat, na.rm = TRUE)
Teg_mean <- rowMeans(Teg_mat, na.rm = TRUE)

log2FC <- log2((Teg_mean + pseudocount) / (Veh_mean + pseudocount))

Veh_log2 <- log2(Veh_mat + pseudocount)
Teg_log2 <- log2(Teg_mat + pseudocount)

nx <- ncol(Veh_log2)
ny <- ncol(Teg_log2)

mean_Veh <- rowMeans(Veh_log2, na.rm = TRUE)
mean_Teg <- rowMeans(Teg_log2, na.rm = TRUE)
var_Veh  <- rowVars(Veh_log2, na.rm = TRUE)
var_Teg  <- rowVars(Teg_log2, na.rm = TRUE)

se2 <- var_Veh / nx + var_Teg / ny
tstat <- (mean_Teg - mean_Veh) / sqrt(se2)

df <- se2^2 / ((var_Veh^2) / (nx^2 * (nx - 1)) +
               (var_Teg^2) / (ny^2 * (ny - 1)))

pval <- 2 * pt(-abs(tstat), df = df)
padj <- p.adjust(pval, method = "BH")

res_tbl <- gene_sig %>%
  transmute(
    gene_id = gene_id,
    symbol = symbol,
    n_promoter_windows = n_promoter_windows,
    Veh_mean = Veh_mean,
    Tegto_mean = Teg_mean,
    log2FC = log2FC,
    pval = pval,
    padj = padj,
    Log10P = -log10(pval)
  ) %>%
  arrange(pval, desc(log2FC))

write.table(
  res_tbl,
  file = out_stats,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

plot_df <- res_tbl %>%
  mutate(
    Change = case_when(
      pval < 0.05 & log2FC > 0 ~ "Up",
      pval < 0.05 & log2FC < 0 ~ "Down",
      TRUE ~ "NS"
    )
  )

plot_df$Change <- factor(plot_df$Change, levels = c("Down", "NS", "Up"))

p <- ggplot(plot_df, aes(x = log2FC, y = Log10P, color = Change)) +
  geom_hline(yintercept = -log10(0.05), linewidth = 0.35, color = "black", alpha = 0.8) +
  geom_vline(xintercept = 0, linewidth = 0.35, color = "black", alpha = 0.8) +
  geom_point(size = 0.85, alpha = 0.75) +
  scale_color_manual(values = c("Down" = "blue", "NS" = "grey75", "Up" = "red")) +
  labs(
    x = "Gene-level promoter H3K27ac log2FC (Tegto vs Veh)",
    y = expression(-log[10](italic(P)))
  ) +
  theme_bw(base_size = 16) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    aspect.ratio = 1,
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7),
    axis.ticks = element_line(linewidth = 0.7, color = "black"),
    axis.text = element_text(size = 16, color = "black"),
    axis.title = element_text(size = 18, color = "black"),
    legend.position = "none"
  )

ggsave(out_pdf, p, width = 6.0, height = 6.0, useDingbats = FALSE)
ggsave(out_png, p, width = 6.0, height = 6.0, dpi = 600)

cat("[OK] Wrote:\n")
cat("  ", out_stats, "\n", sep = "")
cat("  ", out_pdf, "\n", sep = "")
cat("  ", out_png, "\n", sep = "")
