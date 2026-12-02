#!/bin/bash
#SBATCH -J MCF7_ac_gene500
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -o logs/MCF7_ac_gene500.%j.out
#SBATCH -e logs/MCF7_ac_gene500.%j.err

set -eo pipefail

mkdir -p logs 16_genelevel_from_multiBW500bp

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deseq2_env
set -u

export R_LIBS_USER=""
export R_LIBS=""
export R_PROFILE_USER=""
export R_ENVIRON_USER=""

cat > 16_genelevel_from_multiBW500bp_MCF7.R <<'RSCRIPT'
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

mbsum_file <- "15_multiBW_promoter500bp/multiBigwigSummary/MCF7_promoter500bp_multiBigwigSummary.tab"
anno_file  <- "15_multiBW_promoter500bp/annotation/MCF7_unionPeaks_centered500bp.promoter2kb.tsv"

outdir <- "16_genelevel_from_multiBW500bp"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

out_window_tsv <- file.path(outdir, "MCF7_promoter500bp_window_stats.tsv")
out_gene_tsv   <- file.path(outdir, "MCF7_gene_level_promoter_H3K27ac_stats.multiBW500bp.tsv")

tab <- read.table(
  mbsum_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  comment.char = "",
  check.names = FALSE,
  sep = "\t"
)

cn <- colnames(tab)
cn <- sub("^#", "", cn)
cn <- gsub("[`'\"]", "", cn)
cn <- trimws(cn)
colnames(tab) <- cn

Veh_cols   <- c("MCF7_Veh_1.CPM.bw", "MCF7_Veh_2.CPM.bw", "MCF7_Veh_3.CPM.bw")
Tegto_cols <- c("MCF7_Tegto_1.CPM.bw", "MCF7_Tegto_2.CPM.bw", "MCF7_Tegto_3.CPM.bw")

stopifnot(all(Veh_cols %in% colnames(tab)))
stopifnot(all(Tegto_cols %in% colnames(tab)))

chr_col   <- colnames(tab)[1]
start_col <- colnames(tab)[2]
end_col   <- colnames(tab)[3]

safe_t_p <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (sum(is.finite(x)) < 2 || sum(is.finite(y)) < 2) return(NA_real_)
  tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_)
}

pseudo <- 1e-6

window_df <- tab %>%
  transmute(
    chr = as.character(.data[[chr_col]]),
    start = as.numeric(.data[[start_col]]),
    end = as.numeric(.data[[end_col]]),
    Veh_1 = as.numeric(.data[[Veh_cols[1]]]),
    Veh_2 = as.numeric(.data[[Veh_cols[2]]]),
    Veh_3 = as.numeric(.data[[Veh_cols[3]]]),
    Tegto_1 = as.numeric(.data[[Tegto_cols[1]]]),
    Tegto_2 = as.numeric(.data[[Tegto_cols[2]]]),
    Tegto_3 = as.numeric(.data[[Tegto_cols[3]]])
  ) %>%
  mutate(
    window_id = paste(chr, start, end, sep = "_"),
    Veh_mean = rowMeans(across(c(Veh_1, Veh_2, Veh_3)), na.rm = TRUE),
    Tegto_mean = rowMeans(across(c(Tegto_1, Tegto_2, Tegto_3)), na.rm = TRUE),
    log2FC = log2((Tegto_mean + pseudo) / (Veh_mean + pseudo))
  )

pvals <- vapply(seq_len(nrow(window_df)), function(i) {
  safe_t_p(
    c(window_df$Tegto_1[i], window_df$Tegto_2[i], window_df$Tegto_3[i]),
    c(window_df$Veh_1[i], window_df$Veh_2[i], window_df$Veh_3[i])
  )
}, numeric(1))

window_df <- window_df %>%
  mutate(
    pval = pvals,
    padj = p.adjust(pval, method = "BH")
  )

anno <- read.delim(
  anno_file,
  header = FALSE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

stopifnot(ncol(anno) >= 11)

anno2 <- anno %>%
  transmute(
    chr = as.character(V1),
    start = as.numeric(V2),
    end = as.numeric(V3),
    window_id = paste(V1, V2, V3, sep = "_"),
    gene_name = as.character(V8),
    transcript_id = as.character(V9),
    strand = as.character(V10),
    dist_to_tss = as.numeric(V11)
  ) %>%
  filter(!is.na(gene_name), gene_name != "") %>%
  distinct(window_id, gene_name, .keep_all = TRUE)

window_gene_df <- window_df %>%
  inner_join(anno2, by = "window_id")

write_tsv(window_gene_df, out_window_tsv)

cat("Annotated promoter windows:", nrow(window_gene_df), "\n")
cat("Unique genes:", length(unique(window_gene_df$gene_name)), "\n")

if (nrow(window_gene_df) == 0) {
  stop("No annotated promoter windows after join.")
}

gene_df <- window_gene_df %>%
  group_by(gene_name) %>%
  summarise(
    log2FC = mean(log2FC, na.rm = TRUE),
    pval = if (all(is.na(pval))) NA_real_ else min(pval, na.rm = TRUE),
    padj = if (all(is.na(padj))) NA_real_ else min(padj, na.rm = TRUE),
    n_windows = n(),
    neglog10p = -log10(pmax(ifelse(all(is.na(pval)), NA_real_, min(pval, na.rm = TRUE)), 1e-300)),
    group = case_when(
      !is.na(pval) & pval < 0.05 & log2FC > 0 ~ "Up",
      !is.na(pval) & pval < 0.05 & log2FC < 0 ~ "Down",
      TRUE ~ "NS"
    ),
    .groups = "drop"
  ) %>%
  arrange(pval, desc(abs(log2FC)))

write_tsv(gene_df, out_gene_tsv)

cat("Wrote:\n")
cat("  ", out_window_tsv, "\n")
cat("  ", out_gene_tsv, "\n")
cat("\nGene-level counts:\n")
print(table(gene_df$group, useNA = "ifany"))
RSCRIPT

Rscript 16_genelevel_from_multiBW500bp_MCF7.R
