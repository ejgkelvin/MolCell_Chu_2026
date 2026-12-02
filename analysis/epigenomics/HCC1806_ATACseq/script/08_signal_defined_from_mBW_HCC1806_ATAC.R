#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(stringr)
})

infile <- "08_multiBW_peaks/HCC1806_ATAC_unionPeaks_CPM.mBW.tab"
outdir <- "11_signal_defined_from_mBW"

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

message("Parsed columns:")
print(colnames(tab))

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

pc <- 0.01

safe_t_p <- function(x, y) {
  out <- try(t.test(x, y, var.equal = FALSE)$p.value, silent = TRUE)
  if (inherits(out, "try-error")) return(1)
  ifelse(is.na(out), 1, out)
}

res <- tab %>%
  rowwise() %>%
  mutate(
    Veh_1 = .data[[veh_cols[1]]],
    Veh_2 = .data[[veh_cols[2]]],
    Veh_3 = .data[[veh_cols[3]]],
    Tegto_1 = .data[[tegto_cols[1]]],
    Tegto_2 = .data[[tegto_cols[2]]],
    Tegto_3 = .data[[tegto_cols[3]]],
    Veh_mean = mean(c(Veh_1, Veh_2, Veh_3), na.rm = TRUE),
    Tegto_mean = mean(c(Tegto_1, Tegto_2, Tegto_3), na.rm = TRUE),
    delta = Tegto_mean - Veh_mean,
    log2FC = log2((Tegto_mean + pc) / (Veh_mean + pc)),
    pval = safe_t_p(
      c(Veh_1, Veh_2, Veh_3),
      c(Tegto_1, Tegto_2, Tegto_3)
    )
  ) %>%
  ungroup() %>%
  mutate(
    padj = p.adjust(pval, method = "BH"),
    Change = case_when(
      pval < 0.05 & delta > 0 ~ "UP",
      pval < 0.05 & delta < 0 ~ "DOWN",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(pval)

write_tsv(
  res,
  file.path(outdir, "HCC1806_ATAC_unionPeaks_signal_defined_stats.tsv")
)

up_bed <- res %>%
  filter(Change == "UP") %>%
  select(chr, start, end)

down_bed <- res %>%
  filter(Change == "DOWN") %>%
  select(chr, start, end)

write.table(
  up_bed,
  file = file.path(outdir, "HCC1806_ATAC_Tegto_signal_defined_UP.bed"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)

write.table(
  down_bed,
  file = file.path(outdir, "HCC1806_ATAC_Tegto_signal_defined_DOWN.bed"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)

cat("\n=== Signal-defined summary ===\n")
print(table(res$Change))
cat("\nMedian delta (all peaks):", median(res$delta, na.rm = TRUE), "\n")
cat("Median log2FC (all peaks):", median(res$log2FC, na.rm = TRUE), "\n")
cat("Output stats:",
    file.path(outdir, "HCC1806_ATAC_unionPeaks_signal_defined_stats.tsv"), "\n")
cat("Output UP BED:",
    file.path(outdir, "HCC1806_ATAC_Tegto_signal_defined_UP.bed"), "\n")
cat("Output DOWN BED:",
    file.path(outdir, "HCC1806_ATAC_Tegto_signal_defined_DOWN.bed"), "\n")
