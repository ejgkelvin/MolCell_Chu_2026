#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(stringr)
})

infile   <- "08_multiBW_peaks/HCC1806_ATAC_unionPeaks_CPM.mBW.tab"
promoter <- "10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed"
outdir   <- "15_gene_level_volcano"

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

tab <- read.table(
  infile,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  comment.char = ""
)

cn <- colnames(tab)
cn <- sub("^#", "", cn)
cn <- gsub("[`'\"]", "", cn)
cn <- trimws(cn)
colnames(tab) <- cn

veh_cols <- c(
  "HCC1806DMSO1_aln.tn5shift.CPM.bw",
  "HCC1806DMSO2_aln.tn5shift.CPM.bw",
  "HCC1806DMSO3_aln.tn5shift.CPM.bw"
)

tegto_cols <- c(
  "HCC1806PF1_aln.tn5shift.CPM.bw",
  "HCC1806PF2_aln.tn5shift.CPM.bw",
  "HCC1806PF3_aln.tn5shift.CPM.bw"
)

stopifnot(all(c("chr","start","end") %in% colnames(tab)))
stopifnot(all(veh_cols %in% colnames(tab)))
stopifnot(all(tegto_cols %in% colnames(tab)))

tab2 <- tab %>%
  mutate(
    peak_id = paste(chr, start, end, sep = "_")
  )

prom <- read.table(
  promoter,
  sep = "\t",
  header = FALSE,
  stringsAsFactors = FALSE,
  quote = ""
)

colnames(prom) <- c("chr","start","end","transcript_id","gene_id","gene_name","strand")

peak_bed <- tab2 %>%
  select(chr, start, end, peak_id)

write.table(
  peak_bed,
  file = file.path(outdir, "tmp_peaks.bed"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)

write.table(
  prom,
  file = file.path(outdir, "tmp_promoters.bed"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)
