#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-01:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH --job-name H3K27ac_TSS2kb_quant_all3
#SBATCH -o logs/%j.TSSquant.out
#SBATCH -e logs/%j.TSSquant.err

set -euo pipefail
mkdir -p logs results

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deseq2_env
set -u

export MCF7_TAB=~/sicinskilab/cc452/MCF7_H3K27ac/07_TSS2kb/MCF7_TSS2kb.matrix.tab
export DU145_TAB=~/sicinskilab/cc452/DU145_H3K27ac/07_TSS2kb/DU145_TSS2kb.matrix.tab
export MB468_TAB=~/sicinskilab/cc452/MB468_H3K27ac/07_TSS2kb/MB468_TSS2kb.matrix.tab

for f in "$MCF7_TAB" "$DU145_TAB" "$MB468_TAB"; do
  [[ -s "$f" ]] || { echo "[ERROR] Missing or empty matrix.tab: $f" >&2; exit 1; }
done

Rscript - <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

read_matrix_tab <- function(path) {
  dt <- fread(path, sep="\t", header=TRUE, data.table=FALSE, check.names=FALSE)
  if (nrow(dt) == 0) stop("Empty matrix.tab: ", path)
  # deepTools can produce duplicated column names; make unique so dplyr works
  names(dt) <- make.unique(names(dt))
  dt
}

summarize_cellline <- function(path, cellline, n_samples, veh_n, teg_n) {
  dt <- read_matrix_tab(path)

  if (ncol(dt) < n_samples + 3) {
    stop(cellline, ": matrix.tab has too few columns (ncol=", ncol(dt), ")")
  }

  # sample columns = last n_samples columns by position (robust to weird names)
  idx <- (ncol(dt) - n_samples + 1):ncol(dt)
  sig_cols <- names(dt)[idx]

  # region id: prefer "name" column if present (case-insensitive)
  name_col <- names(dt)[tolower(names(dt)) == "name"]
  if (length(name_col) > 0) {
    region_id <- dt[[name_col[1]]]
  } else if (all(c("chr","start","end") %in% tolower(names(dt)))) {
    # find actual case
    chr_col   <- names(dt)[tolower(names(dt))=="chr"][1]
    start_col <- names(dt)[tolower(names(dt))=="start"][1]
    end_col   <- names(dt)[tolower(names(dt))=="end"][1]
    region_id <- paste(dt[[chr_col]], dt[[start_col]], dt[[end_col]], sep=":")
  } else {
    region_id <- paste0("row_", seq_len(nrow(dt)))
  }

  df <- data.frame(region_id=region_id, dt[, sig_cols, drop=FALSE], check.names=FALSE)
  # coerce signal columns to numeric
  for (cc in sig_cols) df[[cc]] <- as.numeric(df[[cc]])

  # For TSS bed, typically 1 row per gene; but aggregate just in case
  agg <- df %>%
    group_by(region_id) %>%
    summarise(across(all_of(sig_cols), ~mean(.x, na.rm=TRUE)), .groups="drop")

  veh_cols <- sig_cols[1:veh_n]
  teg_cols <- sig_cols[(veh_n+1):(veh_n+teg_n)]

  out <- agg %>%
    mutate(
      Veh_mean   = rowMeans(across(all_of(veh_cols)), na.rm=TRUE),
      Tegto_mean = rowMeans(across(all_of(teg_cols)), na.rm=TRUE),
      delta_Tegto_minus_Veh = Tegto_mean - Veh_mean,
      cell_line = cellline
    )

  out
}

mcf7  <- summarize_cellline(Sys.getenv("MCF7_TAB"),  "MCF7",  n_samples=6, veh_n=3, teg_n=3)
du145 <- summarize_cellline(Sys.getenv("DU145_TAB"), "DU145", n_samples=6, veh_n=3, teg_n=3)
mb468 <- summarize_cellline(Sys.getenv("MB468_TAB"), "MB468", n_samples=4, veh_n=2, teg_n=2)

agg_all <- bind_rows(mcf7, du145, mb468)

sum_df <- agg_all %>%
  group_by(cell_line) %>%
  summarise(
    n_regions = n(),
    median_delta = median(delta_Tegto_minus_Veh, na.rm=TRUE),
    iqr_delta = IQR(delta_Tegto_minus_Veh, na.rm=TRUE),
    frac_pos = mean(delta_Tegto_minus_Veh > 0, na.rm=TRUE),
    wilcox_p = suppressWarnings(wilcox.test(delta_Tegto_minus_Veh, mu=0)$p.value),
    .groups="drop"
  )

write.csv(sum_df, "results/TSS2kb_summary_all3.csv", row.names=FALSE)
write.csv(agg_all, "results/TSS2kb_perRegion_delta_all3.csv", row.names=FALSE)

p <- ggplot(agg_all, aes(x=cell_line, y=delta_Tegto_minus_Veh)) +
  geom_boxplot(outlier.shape=NA) +
  geom_jitter(width=0.15, height=0, size=0.4, alpha=0.25) +
  ylab("Promoter H3K27ac (TSS±2kb) mean signal: Tegto − Veh") +
  xlab(NULL) +
  theme_classic(base_size=12)

ggsave("results/TSS2kb_delta_boxplot_all3.pdf", p, width=6.2, height=4.0)
ggsave("results/TSS2kb_delta_boxplot_all3.png", p, width=6.2, height=4.0, dpi=300)

cat("=== TSS±2kb summary (Tegto − Veh) ===\n")
print(sum_df)
RSCRIPT
