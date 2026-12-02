#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
})

indir   <- "17_gene_level_allATAC"
in_mbw  <- "08_multiBW_peaks/HCC1806_ATAC_unionPeaks_CPM.mBW.tab"
in_asn  <- file.path(indir, "HCC1806_allATAC_peak_to_gene_assignments.tsv")
outf    <- file.path(indir, "HCC1806_gene_level_allATAC_assigned_stats.tsv")

# ----------------------------
# Read mBW table
# ----------------------------
tab <- read.table(
  in_mbw,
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
  ) %>%
  select(
    peak_id,
    all_of(veh_cols),
    all_of(tegto_cols)
  )

# ----------------------------
# Read peak->gene assignments
# ----------------------------
asn <- read.table(
  in_asn,
  sep = "\t",
  header = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

colnames(asn) <- c("peak_id", "gene_id", "gene_name", "assign_class")

# ----------------------------
# Join signal and collapse to gene-level
# average all assigned peaks within each replicate
# ----------------------------
dat <- asn %>%
  inner_join(tab2, by = "peak_id")

gene_tbl <- dat %>%
  group_by(gene_id, gene_name) %>%
  summarise(
    n_assigned_peaks = n_distinct(peak_id),
    n_promoter_peaks = n_distinct(peak_id[assign_class == "Promoter"]),
    n_intragenic_peaks = n_distinct(peak_id[assign_class == "Intragenic"]),
    n_distal_peaks = n_distinct(peak_id[assign_class == "Distal"]),
    Veh_1   = mean(.data[[veh_cols[1]]],   na.rm = TRUE),
    Veh_2   = mean(.data[[veh_cols[2]]],   na.rm = TRUE),
    Veh_3   = mean(.data[[veh_cols[3]]],   na.rm = TRUE),
    Tegto_1 = mean(.data[[tegto_cols[1]]], na.rm = TRUE),
    Tegto_2 = mean(.data[[tegto_cols[2]]], na.rm = TRUE),
    Tegto_3 = mean(.data[[tegto_cols[3]]], na.rm = TRUE),
    .groups = "drop"
  )

safe_t_p <- function(x, y) {
  out <- try(t.test(x, y, var.equal = FALSE)$p.value, silent = TRUE)
  if (inherits(out, "try-error")) return(1)
  ifelse(is.na(out), 1, out)
}

pc <- 0.01

res <- gene_tbl %>%
  rowwise() %>%
  mutate(
    Veh_mean   = mean(c(Veh_1, Veh_2, Veh_3), na.rm = TRUE),
    Tegto_mean = mean(c(Tegto_1, Tegto_2, Tegto_3), na.rm = TRUE),
    delta      = Tegto_mean - Veh_mean,
    log2FC     = log2((Tegto_mean + pc) / (Veh_mean + pc)),
    pval       = safe_t_p(
      c(Veh_1, Veh_2, Veh_3),
      c(Tegto_1, Tegto_2, Tegto_3)
    )
  ) %>%
  ungroup() %>%
  mutate(
    padj   = p.adjust(pval, method = "BH"),
    Log10P = -log10(pmax(pval, 1e-300)),
    Change = case_when(
      pval < 0.05 & log2FC > 0 ~ "UP",
      pval < 0.05 & log2FC < 0 ~ "DOWN",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(pval, desc(abs(log2FC)), gene_name)

write_tsv(res, outf)

cat("Done:\n")
cat(" ", outf, "\n\n")
cat("Genes in all-assigned table:", nrow(res), "\n")
cat("UP   :", sum(res$Change == "UP"), "\n")
cat("DOWN :", sum(res$Change == "DOWN"), "\n")
cat("NS   :", sum(res$Change == "NS"), "\n\n")

cat("Top 10 genes by p-value:\n")
print(
  res %>%
    select(gene_name, gene_id, n_assigned_peaks, n_promoter_peaks, n_intragenic_peaks, n_distal_peaks,
           Veh_mean, Tegto_mean, delta, log2FC, pval, padj, Change) %>%
    head(10),
  n = 10, width = Inf
)
