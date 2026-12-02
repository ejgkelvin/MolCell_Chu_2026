#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-00:30
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH --job-name H3K27ac_makeBeds_FDR0.05
#SBATCH -o logs/%j.makeBeds.out
#SBATCH -e logs/%j.makeBeds.err

set -eo pipefail
mkdir -p logs combinatorial

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deseq2_env
set -u

MCF7_CSV=~/sicinskilab/cc452/MCF7_H3K27ac/deseq2/H3K27ac_Tegto_vs_Veh_DESeq2_peaks.csv
DU145_CSV=~/sicinskilab/cc452/DU145_H3K27ac/deseq2/H3K27ac_Tegto_vs_Veh_DESeq2_peaks.csv
MB468_CSV=~/sicinskilab/cc452/MB468_H3K27ac/deseq2/H3K27ac_Tegto_vs_Veh_DESeq2_peaks.csv

Rscript - <<'RSCRIPT'
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

pick_first <- function(cands, cols) {
  hit <- intersect(cands, cols)
  if (length(hit) == 0) NA_character_ else hit[1]
}

make_beds <- function(csv, prefix, alpha=0.05) {
  if (!file.exists(csv)) stop("Missing CSV: ", csv)
  d <- read_csv(csv, show_col_types = FALSE)
  cols <- names(d)

  chr_col   <- pick_first(c("chr","Chr","Chrom","chrom","seqnames","X1"), cols)
  start_col <- pick_first(c("start","Start","chromStart","X2"), cols)
  end_col   <- pick_first(c("end","End","chromEnd","X3"), cols)
  lfc_col   <- pick_first(c("log2FC","log2FoldChange","LFC","lfc"), cols)

  # prefer adjusted p if present
  fdr_col <- pick_first(c("qvalue","padj","FDR","adj.P.Val"), cols)
  if (is.na(fdr_col)) stop("No adjusted p/qvalue/padj column found in: ", csv)

  cat("[INFO]", prefix, "cols:",
      "chr=",chr_col,"start=",start_col,"end=",end_col,"lfc=",lfc_col,"fdr=",fdr_col,"\n")

  if (any(is.na(c(chr_col,start_col,end_col,lfc_col)))) {
    stop("Could not map required columns in ", csv, ". Columns are: ", paste(cols, collapse=", "))
  }

  d2 <- d %>%
    transmute(
      chr   = as.character(.data[[chr_col]]),
      start = as.integer(.data[[start_col]]),
      end   = as.integer(.data[[end_col]]),
      log2FC = as.numeric(.data[[lfc_col]]),
      fdr = as.numeric(.data[[fdr_col]])
    ) %>%
    filter(!is.na(chr), !is.na(start), !is.na(end), !is.na(log2FC), !is.na(fdr)) %>%
    filter(grepl("^chr", chr))

  gain <- d2 %>% filter(fdr < alpha, log2FC > 0) %>% select(chr,start,end)
  loss <- d2 %>% filter(fdr < alpha, log2FC < 0) %>% select(chr,start,end)

  out_gain <- file.path("combinatorial", paste0(prefix, ".GAIN_FDR", alpha, "_signOnly.bed"))
  out_loss <- file.path("combinatorial", paste0(prefix, ".LOSS_FDR", alpha, "_signOnly.bed"))

  write_tsv(gain, out_gain, col_names = FALSE)
  write_tsv(loss, out_loss, col_names = FALSE)

  cat("[OK]", prefix, "GAIN", nrow(gain), "LOSS", nrow(loss), "\n")
}

alpha <- 0.05
make_beds(Sys.getenv("MCF7_CSV"),  "MCF7",  alpha)
make_beds(Sys.getenv("DU145_CSV"), "DU145", alpha)
make_beds(Sys.getenv("MB468_CSV"), "MB468", alpha)
RSCRIPT
