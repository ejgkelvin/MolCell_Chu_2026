#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(msigdbr)
  library(fgsea)
})

workdir <- "/home/cc452/sicinskilab/cc452/MB468_H3K27ac"
setwd(workdir)

infile <- "10_gene_level_volcano/MB468_gene_level_promoter_H3K27ac_stats.tsv"
outdir <- "18_genelevel_enrichment"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

out_gsea_tsv <- file.path(outdir, "MB468_H3K27ac_genelevel_Hallmark_GSEA.tsv")
out_rank_tsv <- file.path(outdir, "MB468_H3K27ac_genelevel_ranked_genes.tsv")
out_pdf      <- file.path(outdir, "MB468_H3K27ac_genelevel_Hallmark_GSEA_topNES.pdf")
out_png      <- file.path(outdir, "MB468_H3K27ac_genelevel_Hallmark_GSEA_topNES.png")

# -----------------------------
# Read gene-level stats
# -----------------------------
df <- read_tsv(infile, show_col_types = FALSE)

stopifnot(all(c("symbol", "log2FC", "pval") %in% colnames(df)))

# Clean and build ranking score
rank_df <- df %>%
  transmute(
    symbol = symbol,
    log2FC = as.numeric(log2FC),
    pval   = as.numeric(pval)
  ) %>%
  filter(!is.na(symbol), symbol != "",
         !is.na(log2FC), !is.na(pval), is.finite(log2FC), is.finite(pval)) %>%
  mutate(
    pval = pmax(pval, 1e-300),
    rank_score = log2FC * (-log10(pval))
  ) %>%
  filter(is.finite(rank_score))

# Deduplicate symbols: keep strongest absolute rank
rank_df <- rank_df %>%
  group_by(symbol) %>%
  slice_max(order_by = abs(rank_score), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(rank_score))

# Deterministic tiny jitter to break ties
rank_df <- rank_df %>%
  mutate(rank_score_jitter = rank_score + seq_len(n()) * 1e-12)

write_tsv(rank_df, out_rank_tsv)

ranks <- rank_df$rank_score_jitter
names(ranks) <- rank_df$symbol
ranks <- sort(ranks, decreasing = TRUE)

cat("[INFO] n_ranked_genes =", length(ranks), "\n")

# -----------------------------
# Hallmark gene sets
# -----------------------------
msig_h <- msigdbr(species = "Homo sapiens", collection = "H")

pathways_h <- split(msig_h$gene_symbol, msig_h$gs_name)
pathways_h <- lapply(pathways_h, unique)

cat("[INFO] n_hallmark_sets =", length(pathways_h), "\n")

# -----------------------------
# fgsea
# -----------------------------
set.seed(1)

fg <- fgsea(
  pathways = pathways_h,
  stats = ranks,
  minSize = 5,
  maxSize = 500,
  eps = 0
) %>%
  as_tibble() %>%
  arrange(pval, desc(abs(NES))) %>%
  mutate(
    pathway_clean = sub("^HALLMARK_", "", pathway),
    direction = ifelse(NES > 0, "Up in Tegto", "Down in Tegto")
  )

write_tsv(fg, out_gsea_tsv)

cat("[INFO] significant pathways (padj < 0.05):", sum(fg$padj < 0.05, na.rm = TRUE), "\n")

# -----------------------------
# Plot top pathways by |NES|
# -----------------------------
plot_df <- fg %>%
  arrange(desc(abs(NES))) %>%
  slice_head(n = 20) %>%
  mutate(
    pathway_clean = factor(pathway_clean, levels = rev(pathway_clean))
  )

p <- ggplot(plot_df, aes(x = NES, y = pathway_clean)) +
  geom_col(aes(fill = NES > 0), width = 0.75) +
  geom_point(aes(size = -log10(padj)), color = "black") +
  scale_fill_manual(values = c("TRUE" = "red", "FALSE" = "blue"), guide = "none") +
  scale_size_continuous(name = expression(-log[10](adj.P))) +
  labs(
    x = "Normalized enrichment score (NES)",
    y = NULL,
    title = "MB468 promoter H3K27ac Hallmark GSEA"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.title.x = element_text(size = 13, color = "black"),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

ggsave(out_pdf, p, width = 8.2, height = 5.8, useDingbats = FALSE)
ggsave(out_png, p, width = 8.2, height = 5.8, dpi = 600)

cat("[OK] Wrote:\n")
cat("  ", out_rank_tsv, "\n", sep = "")
cat("  ", out_gsea_tsv, "\n", sep = "")
cat("  ", out_pdf, "\n", sep = "")
cat("  ", out_png, "\n", sep = "")
