#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(msigdbr)
  library(fgsea)
  library(tibble)
})

infile <- "15_gene_level_volcano/HCC1806_gene_level_promoter_ATAC_stats.tsv"
outdir <- "16_promoter_GSEA"

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

tab <- read_tsv(infile, show_col_types = FALSE)

tab2 <- tab %>%
  filter(!is.na(gene_name), gene_name != "", !is.na(log2FC), !is.na(pval)) %>%
  mutate(
    gene_name  = toupper(gene_name),
    pval_floor = pmax(pval, 1e-300),
    rank_score = log2FC * (-log10(pval_floor))
  ) %>%
  group_by(gene_name) %>%
  summarise(rank_score = rank_score[which.max(abs(rank_score))], .groups = "drop") %>%
  arrange(desc(rank_score)) %>%
  mutate(rank_score = rank_score + seq_len(n()) * 1e-12)

ranks <- tab2$rank_score
names(ranks) <- tab2$gene_name
ranks <- sort(ranks, decreasing = TRUE)

hallmark_df <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  transmute(pathway = gs_name, gene = toupper(gene_symbol))

pathways <- split(hallmark_df$gene, hallmark_df$pathway)

fg <- fgsea(
  pathways = pathways,
  stats    = ranks,
  minSize  = 5,
  maxSize  = 500
) %>%
  as_tibble() %>%
  arrange(desc(abs(NES)))

write_tsv(fg, file.path(outdir, "HCC1806_promoter_ATAC_Hallmark_fgsea.tsv"))

up_genes <- tab %>%
  filter(!is.na(gene_name), gene_name != "", pval < 0.05, log2FC > 0) %>%
  distinct(gene_name) %>%
  arrange(gene_name)

down_genes <- tab %>%
  filter(!is.na(gene_name), gene_name != "", pval < 0.05, log2FC < 0) %>%
  distinct(gene_name) %>%
  arrange(gene_name)

write_tsv(up_genes,   file.path(outdir, "HCC1806_promoter_ATAC_UP_genes.tsv"))
write_tsv(down_genes, file.path(outdir, "HCC1806_promoter_ATAC_DOWN_genes.tsv"))

cat("Done:\n")
cat("  ", file.path(outdir, "HCC1806_promoter_ATAC_Hallmark_fgsea.tsv"), "\n")
cat("  ", file.path(outdir, "HCC1806_promoter_ATAC_UP_genes.tsv"), "\n")
cat("  ", file.path(outdir, "HCC1806_promoter_ATAC_DOWN_genes.tsv"), "\n\n")

cat("Top positive NES pathways:\n")
print(
  fg %>%
    arrange(desc(NES)) %>%
    select(pathway, size, ES, NES, pval, padj) %>%
    head(10),
  n = 10, width = Inf
)

cat("\nTop negative NES pathways:\n")
print(
  fg %>%
    arrange(NES) %>%
    select(pathway, size, ES, NES, pval, padj) %>%
    head(10),
  n = 10, width = Inf
)
