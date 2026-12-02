#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(matrixStats)
})

# ============================================
# Input
# ============================================
tab_file <- "09_scatter_inputs/chipSignals_MB468_H3K27ac_unionPeaks_500bp_CPM.tab"
out_dir  <- "08_signal_defined_regions"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

tab <- read.table(
  tab_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  comment.char = "",
  check.names = FALSE,
  sep = ""
)

# Clean column names
cn <- colnames(tab)
cn <- sub("^#", "", cn)
cn <- gsub("[`'\"]", "", cn)
cn <- trimws(cn)
colnames(tab) <- cn

cat("Parsed columns:\n")
print(colnames(tab))

# ============================================
# Required columns
# ============================================
coord_cols <- c("chr", "start", "end")
Veh_cols   <- c("MB468_Veh_1", "MB468_Veh_2")
Teg_cols   <- c("MB468_Tegto_1", "MB468_Tegto_2")

stopifnot(all(coord_cols %in% colnames(tab)))
stopifnot(all(Veh_cols   %in% colnames(tab)))
stopifnot(all(Teg_cols   %in% colnames(tab)))

Veh_mat <- as.matrix(tab[, Veh_cols, drop = FALSE])
Teg_mat <- as.matrix(tab[, Teg_cols, drop = FALSE])

storage.mode(Veh_mat) <- "numeric"
storage.mode(Teg_mat) <- "numeric"

pseudocount <- 1e-3

# ============================================
# Per-window stats
# ============================================
Veh_mean <- rowMeans(Veh_mat, na.rm = TRUE)
Teg_mean <- rowMeans(Teg_mat, na.rm = TRUE)

delta   <- Teg_mean - Veh_mean
log2_fc <- log2((Teg_mean + pseudocount) / (Veh_mean + pseudocount))

Veh_log2 <- log2(Veh_mat + pseudocount)
Teg_log2 <- log2(Teg_mat + pseudocount)

nx <- ncol(Veh_log2)
ny <- ncol(Teg_log2)

mean_Veh <- rowMeans(Veh_log2, na.rm = TRUE)
mean_Teg <- rowMeans(Teg_log2, na.rm = TRUE)
var_Veh  <- rowVars(Veh_log2, na.rm = TRUE)
var_Teg  <- rowVars(Teg_log2, na.rm = TRUE)

se2   <- var_Veh / nx + var_Teg / ny
tstat <- (mean_Teg - mean_Veh) / sqrt(se2)

df <- se2^2 / ((var_Veh^2) / (nx^2 * (nx - 1)) +
               (var_Teg^2) / (ny^2 * (ny - 1)))

pval <- 2 * pt(-abs(tstat), df = df)

res <- data.frame(
  chr        = tab$chr,
  start      = tab$start,
  end        = tab$end,
  Veh_mean   = Veh_mean,
  Tegto_mean = Teg_mean,
  delta      = delta,
  log2FC     = log2_fc,
  pval       = pval,
  stringsAsFactors = FALSE
)

# ============================================
# Signal-defined classes
# raw P < 0.05 + direction
# ============================================
up_df   <- res[which(res$pval < 0.05 & res$delta > 0), ]
down_df <- res[which(res$pval < 0.05 & res$delta < 0), ]

# Sort for nicer display
up_df   <- up_df[order(-up_df$log2FC, up_df$pval), ]
down_df <- down_df[order(down_df$log2FC, down_df$pval), ]

cat("n_up:", nrow(up_df), "\n")
cat("n_down:", nrow(down_df), "\n")

# Save stats
write.table(
  res,
  file = file.path(out_dir, "MB468_H3K27ac_unionPeaks_500bp_signal_stats.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# BED6 with a label + score placeholder
make_bed6 <- function(df, prefix) {
  data.frame(
    chr    = df$chr,
    start  = as.integer(df$start),
    end    = as.integer(df$end),
    name   = paste0(prefix, "_", seq_len(nrow(df))),
    score  = 0,
    strand = ".",
    stringsAsFactors = FALSE
  )
}

up_bed   <- make_bed6(up_df, "UP")
down_bed <- make_bed6(down_df, "DOWN")

write.table(
  up_bed,
  file = file.path(out_dir, "MB468_H3K27ac_signalUP_rawP0.05_500bp.bed"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)

write.table(
  down_bed,
  file = file.path(out_dir, "MB468_H3K27ac_signalDOWN_rawP0.05_500bp.bed"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)

cat("\n[OK] Wrote:\n")
cat("  ", file.path(out_dir, "MB468_H3K27ac_unionPeaks_500bp_signal_stats.tsv"), "\n", sep = "")
cat("  ", file.path(out_dir, "MB468_H3K27ac_signalUP_rawP0.05_500bp.bed"), "\n", sep = "")
cat("  ", file.path(out_dir, "MB468_H3K27ac_signalDOWN_rawP0.05_500bp.bed"), "\n", sep = "")
