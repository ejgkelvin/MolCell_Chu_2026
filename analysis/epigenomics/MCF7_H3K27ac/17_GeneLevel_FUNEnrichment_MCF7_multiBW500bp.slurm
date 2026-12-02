#!/bin/bash
#SBATCH -J MCF7_ac_GSEA
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=16G
#SBATCH -t 06:00:00
#SBATCH -o logs/MCF7_ac_GSEA.%j.out
#SBATCH -e logs/MCF7_ac_GSEA.%j.err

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

cat > 17_GeneLevel_FUNEnrichment_MCF7_multiBW500bp.R <<'RSCRIPT'
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(clusterProfiler)
  library(msigdbr)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(tibble)
})

# =============================
# Input / output
# =============================
infile <- "16_genelevel_from_multiBW500bp/MCF7_gene_level_promoter_H3K27ac_stats.multiBW500bp.tsv"
outdir <- "17_H3K27ac_genelevel_enrichment_multiBW500bp"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

set.seed(1)

# =============================
# Load stats
# =============================
df <- readr::read_tsv(infile, show_col_types = FALSE) %>%
  dplyr::mutate(
    gene_symbol = gene_name,
    gene_symbol = ifelse(is.na(gene_symbol) | gene_symbol == "", NA_character_, gene_symbol),
    rank_score = log2FC * (-log10(pmax(pval, 1e-300)))
  )

# Keep one row per gene symbol: choose strongest absolute rank
df_u <- df %>%
  dplyr::filter(!is.na(gene_symbol), gene_symbol != "") %>%
  dplyr::group_by(gene_symbol) %>%
  dplyr::slice_max(order_by = abs(rank_score), n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

# =============================
# Up genes for ORA
# =============================
up_genes <- df_u %>%
  dplyr::filter(pval < 0.05, log2FC > 0) %>%
  dplyr::pull(gene_symbol) %>%
  unique()

readr::write_tsv(
  tibble::tibble(gene_symbol = up_genes),
  file.path(outdir, "MCF7_H3K27ac_promoterUp_genes.tsv")
)

# =============================
# Ranked list for GSEA
# =============================
rank_df <- df_u %>%
  dplyr::arrange(desc(rank_score), gene_symbol) %>%
  dplyr::mutate(
    rank_score_jitter = rank_score + seq_len(dplyr::n()) * 1e-12
  ) %>%
  dplyr::select(gene_symbol, log2FC, pval, rank_score, rank_score_jitter)

ranks <- rank_df$rank_score_jitter
names(ranks) <- rank_df$gene_symbol
ranks <- sort(ranks, decreasing = TRUE)

readr::write_tsv(
  rank_df,
  file.path(outdir, "MCF7_H3K27ac_promoter_ranked_genes.tsv")
)

# =============================
# Hallmark gene sets
# =============================
msig_h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H") %>%
  dplyr::select(gs_name, gene_symbol)

# =============================
# ORA: Hallmark
# =============================
ora_h <- clusterProfiler::enricher(
  gene = up_genes,
  TERM2GENE = msig_h,
  pAdjustMethod = "BH"
)

ora_h_tbl <- if (!is.null(ora_h) && nrow(as.data.frame(ora_h)) > 0) {
  tibble::as_tibble(as.data.frame(ora_h)) %>%
    dplyr::arrange(pvalue, p.adjust, dplyr::desc(Count))
} else {
  tibble::tibble()
}

readr::write_tsv(
  ora_h_tbl,
  file.path(outdir, "MCF7_H3K27ac_promoterUp_ORA_Hallmark.tsv")
)

# =============================
# ORA: GO BP
# =============================
ora_go <- clusterProfiler::enrichGO(
  gene = up_genes,
  OrgDb = org.Hs.eg.db::org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  readable = TRUE
)

ora_go_tbl <- if (!is.null(ora_go) && nrow(as.data.frame(ora_go)) > 0) {
  tibble::as_tibble(as.data.frame(ora_go)) %>%
    dplyr::arrange(pvalue, p.adjust, dplyr::desc(Count))
} else {
  tibble::tibble()
}

readr::write_tsv(
  ora_go_tbl,
  file.path(outdir, "MCF7_H3K27ac_promoterUp_ORA_GO_BP.tsv")
)

# =============================
# GSEA: Hallmark
# =============================
gsea_h <- clusterProfiler::GSEA(
  geneList = ranks,
  TERM2GENE = msig_h,
  pAdjustMethod = "BH",
  minGSSize = 5,
  maxGSSize = 500,
  pvalueCutoff = 1,
  eps = 0,
  verbose = FALSE
)

gsea_h_tbl <- if (!is.null(gsea_h) && nrow(as.data.frame(gsea_h)) > 0) {
  tibble::as_tibble(as.data.frame(gsea_h)) %>%
    dplyr::arrange(pvalue, p.adjust, dplyr::desc(abs(NES)))
} else {
  tibble::tibble()
}

readr::write_tsv(
  gsea_h_tbl,
  file.path(outdir, "MCF7_H3K27ac_promoter_GSEA_Hallmark.tsv")
)

cat("Done.\n")
RSCRIPT

Rscript 17_GeneLevel_FUNEnrichment_MCF7_multiBW500bp.R
