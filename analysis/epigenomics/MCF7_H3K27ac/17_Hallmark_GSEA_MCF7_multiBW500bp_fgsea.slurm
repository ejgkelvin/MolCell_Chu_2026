#!/bin/bash
#SBATCH -J MCF7_ac_fgsea
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=12G
#SBATCH -t 04:00:00
#SBATCH -o logs/MCF7_ac_fgsea.%j.out
#SBATCH -e logs/MCF7_ac_fgsea.%j.err

set -eo pipefail

mkdir -p logs 17_H3K27ac_genelevel_enrichment_multiBW500bp

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deseq2_env
set -u

export R_LIBS_USER=""
export R_LIBS=""
export R_PROFILE_USER=""
export R_ENVIRON_USER=""

cat > 17_Hallmark_GSEA_MCF7_multiBW500bp_fgsea.R <<'RSCRIPT'
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(msigdbr)
  library(fgsea)
})

infile <- "16_genelevel_from_multiBW500bp/MCF7_gene_level_promoter_H3K27ac_stats.multiBW500bp.tsv"
outdir <- "17_H3K27ac_genelevel_enrichment_multiBW500bp"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

out_rank_tsv <- file.path(outdir, "MCF7_H3K27ac_promoter_ranked_genes.multiBW500bp.tsv")
out_gsea_tsv <- file.path(outdir, "MCF7_H3K27ac_promoter_GSEA_Hallmark.multiBW500bp.tsv")
out_pdf      <- file.path(outdir, "MCF7_H3K27ac_promoter_GSEA_Hallmark_dotplot.multiBW500bp.pdf")
out_png      <- file.path(outdir, "MCF7_H3K27ac_promoter_GSEA_Hallmark_dotplot.multiBW500bp.png")

df <- read_tsv(infile, show_col_types = FALSE)
stopifnot(all(c("gene_name", "log2FC", "pval") %in% colnames(df)))

rank_df <- df %>%
  transmute(
    gene_symbol = gene_name,
    log2FC = as.numeric(log2FC),
    pval = as.numeric(pval)
  ) %>%
  filter(!is.na(gene_symbol), gene_symbol != "", is.finite(log2FC), is.finite(pval)) %>%
  mutate(
    pval = pmax(pval, 1e-300),
    rank_score = log2FC * (-log10(pval))
  ) %>%
  filter(is.finite(rank_score)) %>%
  group_by(gene_symbol) %>%
  slice_max(order_by = abs(rank_score), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(rank_score), gene_symbol) %>%
  mutate(rank_score_jitter = rank_score + seq_len(n()) * 1e-12)

write_tsv(rank_df, out_rank_tsv)

ranks <- rank_df$rank_score_jitter
names(ranks) <- rank_df$gene_symbol
ranks <- sort(ranks, decreasing = TRUE)

cat("Ranked genes:", length(ranks), "\n")
if (length(ranks) == 0) stop("No ranked genes available for fgsea.")

msig_h <- msigdbr(species = "Homo sapiens", collection = "H")
pathways_h <- split(msig_h$gene_symbol, msig_h$gs_name)
pathways_h <- lapply(pathways_h, unique)

all_positive <- all(ranks > 0)

fg <- fgsea(
  pathways = pathways_h,
  stats = ranks,
  minSize = 5,
  maxSize = 500,
  eps = 0,
  scoreType = if (all_positive) "pos" else "std"
) %>%
  as_tibble() %>%
  mutate(
    pathway_clean = sub("^HALLMARK_", "", pathway),
    minusLog10P = -log10(pmax(pval, 1e-300)),
    minusLog10Padj = -log10(pmax(padj, 1e-300)),
    absNES = abs(NES)
  ) %>%
  arrange(pval, padj, desc(absNES))

write_tsv(fg, out_gsea_tsv)

plot_df <- if (all_positive) {
  fg %>% arrange(desc(NES), pval) %>% slice_head(n = 20)
} else {
  bind_rows(
    fg %>% arrange(desc(NES)) %>% slice_head(n = 10),
    fg %>% arrange(NES) %>% slice_head(n = 10)
  ) %>% distinct(pathway, .keep_all = TRUE)
} %>%
  arrange(NES) %>%
  mutate(pathway_clean = factor(pathway_clean, levels = pathway_clean))

p <- ggplot(plot_df, aes(x = NES, y = pathway_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, color = "grey40") +
  geom_point(aes(size = minusLog10P, color = NES)) +
  scale_size_continuous(name = expression(-log[10](italic(P))), range = c(2, 8)) +
  {if (all_positive)
      scale_color_gradient(low = "white", high = "tomato", name = "NES")
    else
      scale_color_gradient2(low = "blue", mid = "white", high = "tomato", midpoint = 0, name = "NES")} +
  labs(x = "NES", y = NULL) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 14, color = "black"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  )

ggsave(out_pdf, p, width = 7.2, height = 5.8, useDingbats = FALSE)
ggsave(out_png, p, width = 7.2, height = 5.8, dpi = 600)

cat("Wrote:\n")
cat("  ", out_rank_tsv, "\n")
cat("  ", out_gsea_tsv, "\n")
cat("  ", out_pdf, "\n")
cat("  ", out_png, "\n")
RSCRIPT

Rscript 17_Hallmark_GSEA_MCF7_multiBW500bp_fgsea.R
