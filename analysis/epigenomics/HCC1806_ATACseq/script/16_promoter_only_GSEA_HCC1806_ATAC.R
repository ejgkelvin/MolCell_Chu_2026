#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(msigdbr)
  library(clusterProfiler)
})

infile <- "15_gene_level_volcano/HCC1806_gene_level_promoter_ATAC_stats.tsv"
outdir <- "16_promoter_GSEA"

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

tab <- read_tsv(infile, show_col_types = FALSE)

tab2 <- tab %>%
  filter(!is.na(gene_name), gene_name != "", !is.na(log2FC), !is.na(pval)) %>%
  mutate(
    pval_floor  = pmax(pval, 1e-300),
    rank_score  = log2FC * (-log10(pval_floor)),
    rank_score  = rank_score + seq_len(n()) * 1e-12
  ) %>%
  arrange(desc(rank_score))

ranks <- tab2$rank_score
names(ranks) <- tab2$gene_name
ranks <- sort(ranks, decreasing = TRUE)

msig_h <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  select(gs_name, gene_symbol)

gsea_res <- GSEA(
  geneList      = ranks,
  TERM2GENE     = msig_h,
  minGSSize     = 5,
  pvalueCutoff  = 1,
  verbose       = FALSE
)

if (!is.null(gsea_res) && nrow(as.data.frame(gsea_res)) > 0) {
  gsea_tbl <- as.data.frame(gsea_res) %>%
    arrange(desc(abs(NES)))
  write_tsv(gsea_tbl, file.path(outdir, "HCC1806_promoter_ATAC_Hallmark_GSEA.tsv"))
} else {
  write_tsv(tibble(), file.path(outdir, "HCC1806_promoter_ATAC_Hallmark_GSEA.tsv"))
}

up_genes <- tab2 %>%
  filter(pval < 0.05, log2FC > 0) %>%
  distinct(gene_name) %>%
  pull(gene_name)

down_genes <- tab2 %>%
  filter(pval < 0.05, log2FC < 0) %>%
  distinct(gene_name) %>%
  pull(gene_name)

write_tsv(tibble(gene_name = up_genes),
          file.path(outdir, "HCC1806_promoter_ATAC_UP_genes.tsv"))
write_tsv(tibble(gene_name = down_genes),
          file.path(outdir, "HCC1806_promoter_ATAC_DOWN_genes.tsv"))

cat("Done:\n")
cat("  ", file.path(outdir, "HCC1806_promoter_ATAC_Hallmark_GSEA.tsv"), "\n")
cat("  ", file.path(outdir, "HCC1806_promoter_ATAC_UP_genes.tsv"), "\n")
cat("  ", file.path(outdir, "HCC1806_promoter_ATAC_DOWN_genes.tsv"), "\n\n")

if (!is.null(gsea_res) && nrow(as.data.frame(gsea_res)) > 0) {
  gsea_tbl <- as.data.frame(gsea_res)

  cat("Top positive NES pathways:\n")
  print(
    gsea_tbl %>%
      arrange(desc(NES)) %>%
      select(ID, Description, setSize, enrichmentScore, NES, pvalue, p.adjust) %>%
      head(10),
    n = 10, width = Inf
  )

  cat("\nTop negative NES pathways:\n")
  print(
    gsea_tbl %>%
      arrange(NES) %>%
      select(ID, Description, setSize, enrichmentScore, NES, pvalue, p.adjust) %>%
      head(10),
    n = 10, width = Inf
  )
} else {
  cat("No GSEA results returned.\n")
}
