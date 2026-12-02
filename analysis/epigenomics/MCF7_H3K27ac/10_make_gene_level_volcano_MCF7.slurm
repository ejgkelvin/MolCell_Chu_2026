#!/bin/bash
#SBATCH -J MCF7_geneVolcano
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=8G
#SBATCH -t 04:00:00
#SBATCH -o logs/MCF7_geneVolcano.%j.out
#SBATCH -e logs/MCF7_geneVolcano.%j.err

set -eo pipefail

mkdir -p logs 10_gene_level_volcano

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deseq2_env
set -u

export R_LIBS_USER=""
export R_LIBS=""
export R_PROFILE_USER=""
export R_ENVIRON_USER=""

cat > 10_make_gene_level_volcano_MCF7.R <<'RSCRIPT'
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
})

# -----------------------------
# Input
# -----------------------------
peak_stats_file <- "deseq2/H3K27ac_Tegto_vs_Veh_DESeq2_peaks.csv"
annot_file      <- "downstream/annotation_bedtools/ALLPEAKS.closestTSS.annot.tsv"

out_dir  <- "10_gene_level_volcano"
out_file <- file.path(out_dir, "MCF7_gene_level_promoter_H3K27ac_stats.tsv")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

PROMOTER_BP <- 2000

# -----------------------------
# Helpers
# -----------------------------
find_col <- function(df, candidates, required = TRUE) {
  nms <- colnames(df)
  idx <- which(tolower(nms) %in% tolower(candidates))
  if (length(idx) > 0) return(nms[idx[1]])
  if (required) stop("Could not find column among: ", paste(candidates, collapse = ", "))
  return(NA_character_)
}

# -----------------------------
# Read peak-level DESeq2 stats
# -----------------------------
peak_df <- readr::read_csv(peak_stats_file, show_col_types = FALSE)

cat("Peak stats columns:\n")
print(colnames(peak_df))

peak_id_col <- find_col(peak_df, c("peak_id", "peak", "id"), required = FALSE)
chr_col     <- find_col(peak_df, c("chr", "chrom", "seqnames"), required = FALSE)
start_col   <- find_col(peak_df, c("start"), required = FALSE)
end_col     <- find_col(peak_df, c("end"), required = FALSE)
lfc_col     <- find_col(peak_df, c("log2FoldChange", "log2fc", "log2FC", "lfc"))
pval_col    <- find_col(peak_df, c("pvalue", "pval", "p_value"))
padj_col    <- find_col(peak_df, c("padj", "adj_p", "fdr"), required = FALSE)

peak_df2 <- peak_df %>%
  mutate(
    peak_id = if (!is.na(peak_id_col)) .data[[peak_id_col]] else paste0("peak_", row_number()),
    chr   = if (!is.na(chr_col)) .data[[chr_col]] else NA,
    start = if (!is.na(start_col)) .data[[start_col]] else NA,
    end   = if (!is.na(end_col)) .data[[end_col]] else NA,
    log2FC = as.numeric(.data[[lfc_col]]),
    pval   = as.numeric(.data[[pval_col]]),
    padj   = if (!is.na(padj_col)) as.numeric(.data[[padj_col]]) else NA_real_,
    peak_coord = ifelse(
      !is.na(chr) & !is.na(start) & !is.na(end),
      paste(chr, start, end, sep = "_"),
      NA_character_
    )
  )

# -----------------------------
# Read bedtools annotation
# -----------------------------
ann <- read.delim(
  annot_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("Annotation columns:\n")
print(colnames(ann))

ann_chr_col   <- find_col(ann, c("chr", "chrom", "seqnames"), required = FALSE)
ann_start_col <- find_col(ann, c("start"), required = FALSE)
ann_end_col   <- find_col(ann, c("end"), required = FALSE)

gene_col <- find_col(
  ann,
  c("gene_name", "gene", "symbol", "nearest_gene", "name"),
  required = FALSE
)

dist_col <- find_col(
  ann,
  c("dist_to_tss", "distance_to_tss", "dist", "distance", "D_a", "d_a"),
  required = FALSE
)

if (is.na(gene_col)) stop("Could not find gene column in annotation file.")
if (is.na(dist_col)) stop("Could not find distance-to-TSS column in annotation file.")

ann2 <- ann %>%
  mutate(
    chr = if (!is.na(ann_chr_col)) .data[[ann_chr_col]] else NA,
    start = if (!is.na(ann_start_col)) .data[[ann_start_col]] else NA,
    end = if (!is.na(ann_end_col)) .data[[ann_end_col]] else NA,
    gene_name = as.character(.data[[gene_col]]),
    dist_to_tss = suppressWarnings(as.numeric(.data[[dist_col]])),
    peak_coord = ifelse(
      !is.na(chr) & !is.na(start) & !is.na(end),
      paste(chr, start, end, sep = "_"),
      NA_character_
    )
  ) %>%
  distinct(peak_coord, .keep_all = TRUE)

# -----------------------------
# Join + restrict to promoter peaks
# -----------------------------
promoter_peaks <- peak_df2 %>%
  left_join(
    ann2 %>% select(peak_coord, gene_name, dist_to_tss),
    by = "peak_coord"
  ) %>%
  filter(
    !is.na(gene_name),
    gene_name != "",
    !is.na(dist_to_tss),
    abs(dist_to_tss) <= PROMOTER_BP
  )

cat("Promoter peaks retained:", nrow(promoter_peaks), "\n")

# -----------------------------
# Collapse to gene level
# -----------------------------
gene_df <- promoter_peaks %>%
  group_by(gene_name) %>%
  summarise(
    log2FC = mean(log2FC, na.rm = TRUE),
    pval = min(pval, na.rm = TRUE),
    padj = min(padj, na.rm = TRUE),
    n_windows = n(),
    .groups = "drop"
  ) %>%
  mutate(
    neglog10p = -log10(pmax(pval, 1e-300)),
    group = case_when(
      pval < 0.05 & log2FC > 0 ~ "Up",
      pval < 0.05 & log2FC < 0 ~ "Down",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(pval, desc(abs(log2FC)))

readr::write_tsv(gene_df, out_file)

cat("Wrote:\n")
cat("  ", out_file, "\n")
cat("\nSummary:\n")
print(table(gene_df$group, useNA = "ifany"))
cat("Genes:", nrow(gene_df), "\n")
RSCRIPT

Rscript 10_make_gene_level_volcano_MCF7.R
