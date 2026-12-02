#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-02:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH --job-name DU145_H3K27ac_DESeq2
#SBATCH -o logs/%j.deseq2.out
#SBATCH -e logs/%j.deseq2.err

set -eo pipefail
mkdir -p logs deseq2 downstream

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deseq2_env
set -u

Rscript - <<'RSCRIPT'
suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(apeglm)
})

in_counts <- "counts/H3K27ac_multicov.tsv"
out_csv   <- "deseq2/H3K27ac_Tegto_vs_Veh_DESeq2_peaks.csv"

cts <- readr::read_tsv(in_counts, col_names = FALSE, show_col_types = FALSE)
stopifnot(ncol(cts) >= 9)  # 3 bed cols + 6 samples

peak_tbl <- cts %>% transmute(chr=X1, start=X2, end=X3)
count_mat <- as.matrix(cts[,4:ncol(cts)])
storage.mode(count_mat) <- "integer"

meta <- tibble(
  sample_id = c("DU145_Veh_1","DU145_Veh_2","DU145_Veh_3","DU145_Tegto_1","DU145_Tegto_2","DU145_Tegto_3"),
  condition = factor(c("Veh","Veh","Veh","Tegto","Tegto","Tegto"), levels=c("Veh","Tegto"))
)
stopifnot(ncol(count_mat) == nrow(meta))
colnames(count_mat) <- meta$sample_id
rownames(meta) <- meta$sample_id

dds <- DESeqDataSetFromMatrix(countData=count_mat, colData=meta, design=~condition)
dds <- DESeq(dds)

rn <- resultsNames(dds)
message("[INFO] resultsNames(dds): ", paste(rn, collapse=", "))

coef_name <- if ("condition_Tegto_vs_Veh" %in% rn) "condition_Tegto_vs_Veh" else {
  hits <- grep("condition.*Tegto.*Veh", rn, value=TRUE)
  if (length(hits) == 0) NA_character_ else hits[1]
}
if (is.na(coef_name)) stop("Could not find Tegto vs Veh coef in resultsNames(dds).")
message("[INFO] Using coef: ", coef_name)

res_shr <- lfcShrink(dds, coef=coef_name, type="apeglm")
res_df <- as.data.frame(res_shr)
message("[INFO] DESeq2 result columns: ", paste(colnames(res_df), collapse=", "))

lfc_col <- if ("log2FoldChange" %in% colnames(res_df)) "log2FoldChange" else {
  hits <- grep("log2.*FoldChange", colnames(res_df), value=TRUE)
  if (length(hits) == 0) NA_character_ else hits[1]
}
if (is.na(lfc_col)) stop("No log2FC column found.")
if (!("padj" %in% colnames(res_df))) stop("No padj column found.")

res_tbl <- res_df %>%
  tibble::rownames_to_column("peak_idx") %>%
  bind_cols(peak_tbl) %>%
  mutate(
    log2FC = .data[[lfc_col]],
    qvalue = .data[["padj"]]
  )

front <- c("peak_idx","chr","start","end","baseMean","log2FC","lfcSE","pvalue","qvalue")
if ("stat" %in% colnames(res_tbl)) {
  front <- c("peak_idx","chr","start","end","baseMean","log2FC","lfcSE","stat","pvalue","qvalue")
}
front <- intersect(front, colnames(res_tbl))

res_tbl <- res_tbl %>%
  select(all_of(front), everything()) %>%
  arrange(qvalue)

dir.create("deseq2", showWarnings = FALSE, recursive = TRUE)
readr::write_csv(res_tbl, out_csv)

GAIN <- res_tbl %>% filter(!is.na(qvalue), qvalue < 0.05, log2FC >= 1.0) %>% transmute(chr,start,end)
LOSS <- res_tbl %>% filter(!is.na(qvalue), qvalue < 0.05, log2FC <= -1.0) %>% transmute(chr,start,end)

readr::write_tsv(GAIN, "downstream/H3K27ac_GAIN_in_Tegto_padj0.05_lfc1.bed", col_names=FALSE)
readr::write_tsv(LOSS, "downstream/H3K27ac_LOSS_in_Tegto_padj0.05_lfc1.bed", col_names=FALSE)

message("[OK] Wrote: ", out_csv)
message("[OK] GAIN peaks: ", nrow(GAIN), " ; LOSS peaks: ", nrow(LOSS))
RSCRIPT
