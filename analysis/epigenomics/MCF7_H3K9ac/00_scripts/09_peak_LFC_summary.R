#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(readr)
})

f <- "07_deseq2/MCF7_H3K9ac_Tegto_vs_Veh.DESeq2_all_peaks.tsv"
d <- read_tsv(f, show_col_types = FALSE)
x <- d$log2FoldChange
x <- x[!is.na(x)]

cat("n=", length(x), "\n")
cat("min=", min(x), "\n")
cat("median=", median(x), "\n")
cat("max=", max(x), "\n")
