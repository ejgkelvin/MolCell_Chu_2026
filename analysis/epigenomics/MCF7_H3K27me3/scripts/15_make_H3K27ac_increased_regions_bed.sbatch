#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -J MCF7_acGainBed
#SBATCH -o logs/MCF7_acGainBed.%j.out
#SBATCH -e logs/MCF7_acGainBed.%j.err

set -euo pipefail

ME3_DIR="/home/cc452/sicinskilab/cc452/MCF7_H3K27me3"

cd "${ME3_DIR}"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate rplot_env
set -u

cat > scripts/15_make_H3K27ac_increased_regions_bed.R <<'RSCRIPT'
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# =========================================================
# INPUT
# =========================================================
infile <- "/home/cc452/sicinskilab/cc452/MCF7_H3K27ac/09_scatter_inputs/chipSignals_MCF7_H3K27ac_unionPeaks_500bp_CPM.tab"

out_tsv <- "downstream/H3K27ac_increased_regions/MCF7_H3K27ac_increased_regions_signal_summary.tsv"
out_bed <- "downstream/H3K27ac_increased_regions/MCF7_H3K27ac_increased_regions.bed"

Veh_cols   <- c("MCF7_Veh_1", "MCF7_Veh_2", "MCF7_Veh_3")
Tegto_cols <- c("MCF7_Tegto_1", "MCF7_Tegto_2", "MCF7_Tegto_3")

FC_CUT <- 0.58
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
# SIGNAL-BASED INCREASE
# =========================================================
tab2 <- tab %>%
  mutate(
    start = as.numeric(start),
    end   = as.numeric(end),
    Veh_mean   = rowMeans(as.matrix(select(., all_of(Veh_cols))), na.rm = TRUE),
    Tegto_mean = rowMeans(as.matrix(select(., all_of(Tegto_cols))), na.rm = TRUE),
    log2FC_signal = log2((Tegto_mean + EPS) / (Veh_mean + EPS)),
    direction = case_when(
      log2FC_signal >=  FC_CUT ~ "GAIN",
      log2FC_signal <= -FC_CUT ~ "LOSS",
      TRUE ~ "NS"
    )
  )

gain_df <- tab2 %>%
  filter(direction == "GAIN") %>%
  arrange(desc(log2FC_signal))

cat("Total rows:", nrow(tab2), "\n")
cat("GAIN rows:", nrow(gain_df), "\n")

write.table(
  gain_df,
  file = out_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  gain_df %>% select(chr, start, end),
  file = out_bed,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

cat("Wrote:\n")
cat("  ", out_tsv, "\n")
cat("  ", out_bed, "\n")
RSCRIPT

Rscript scripts/15_make_H3K27ac_increased_regions_bed.R
