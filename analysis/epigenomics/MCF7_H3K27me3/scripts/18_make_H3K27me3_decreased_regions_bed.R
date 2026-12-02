#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
})

# =========================================================
# INPUT
# =========================================================
infile <- "09_scatter_inputs/chipSignals_MCF7_H3K27me3_unionPeaks_500bp.tab"

out_tsv <- "downstream/H3K27me3_decreased_regions/MCF7_H3K27me3_decreased_regions_signal_summary.tsv"
out_bed <- "downstream/H3K27me3_decreased_regions/MCF7_H3K27me3_decreased_regions.bed"

Veh_cols   <- c("MCF7_Veh_1",   "MCF7_Veh_2")
Tegto_cols <- c("MCF7_Tegto_1", "MCF7_Tegto_2")

LOSS_CUT <- -0.58
EPS <- 1e-6

# =========================================================
# READ
# =========================================================
tab <- read.table(
  infile,
  header = TRUE,
  stringsAsFactors = FALSE,
  comment.char = "",
  check.names = FALSE,
  sep = ""
)

cn <- colnames(tab)
cn <- sub("^#", "", cn)
cn <- gsub("[`'\"]", "", cn)
cn <- trimws(cn)
colnames(tab) <- cn

cat("Parsed columns:\n")
print(colnames(tab))

stopifnot(all(c("chr", "start", "end") %in% colnames(tab)))
stopifnot(all(Veh_cols %in% colnames(tab)))
stopifnot(all(Tegto_cols %in% colnames(tab)))

# =========================================================
# SIGNAL-BASED LOSS
# =========================================================
tab2 <- tab %>%
  mutate(
    start = as.numeric(start),
    end   = as.numeric(end),
    Veh_mean   = rowMeans(as.matrix(select(., all_of(Veh_cols))), na.rm = TRUE),
    Tegto_mean = rowMeans(as.matrix(select(., all_of(Tegto_cols))), na.rm = TRUE),
    log2FC_signal = log2((Tegto_mean + EPS) / (Veh_mean + EPS)),
    direction = case_when(
      log2FC_signal <= LOSS_CUT ~ "LOSS",
      log2FC_signal >= -LOSS_CUT ~ "GAIN",
      TRUE ~ "NS"
    )
  )

loss_df <- tab2 %>%
  filter(direction == "LOSS") %>%
  arrange(log2FC_signal)

cat("Total rows:", nrow(tab2), "\n")
cat("LOSS rows:", nrow(loss_df), "\n")

write.table(
  loss_df,
  file = out_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  loss_df %>% select(chr, start, end),
  file = out_bed,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

cat("Wrote:\n")
cat("  ", out_tsv, "\n")
cat("  ", out_bed, "\n")
