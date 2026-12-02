#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(matrixStats)
})

tab_file <- "09_scatter_inputs/chipSignals_DU145_H3K27ac_unionPeaks_500bp.tab"
out_dir  <- "signal_defined"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

tab <- read.table(
  tab_file,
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

Veh_cols   <- c("DU145_Veh_1","DU145_Veh_2","DU145_Veh_3")
Tegto_cols <- c("DU145_Tegto_1","DU145_Tegto_2","DU145_Tegto_3")

stopifnot(all(Veh_cols %in% colnames(tab)))
stopifnot(all(Tegto_cols %in% colnames(tab)))

Veh_mat   <- as.matrix(tab[, Veh_cols, drop = FALSE])
Tegto_mat <- as.matrix(tab[, Tegto_cols, drop = FALSE])

pseudocount <- 1e-3

Veh_mean   <- rowMeans(Veh_mat, na.rm = TRUE)
Tegto_mean <- rowMeans(Tegto_mat, na.rm = TRUE)

delta   <- Tegto_mean - Veh_mean
log2_fc <- log2((Tegto_mean + pseudocount) / (Veh_mean + pseudocount))
mean_signal <- (Veh_mean + Tegto_mean) / 2

Veh_log2   <- log2(Veh_mat + pseudocount)
Tegto_log2 <- log2(Tegto_mat + pseudocount)

nx <- ncol(Veh_log2)
ny <- ncol(Tegto_log2)

mean_Veh_log2   <- rowMeans(Veh_log2, na.rm = TRUE)
mean_Tegto_log2 <- rowMeans(Tegto_log2, na.rm = TRUE)

var_Veh   <- rowVars(Veh_log2, na.rm = TRUE)
var_Tegto <- rowVars(Tegto_log2, na.rm = TRUE)

se2 <- var_Veh / nx + var_Tegto / ny
bad <- !is.finite(se2) | se2 <= 0
se2[bad] <- NA_real_

tstat <- (mean_Tegto_log2 - mean_Veh_log2) / sqrt(se2)

df <- se2^2 / ((var_Veh^2) / (nx^2 * (nx - 1)) +
               (var_Tegto^2) / (ny^2 * (ny - 1)))

pval <- 2 * pt(-abs(tstat), df = df)
pval[!is.finite(pval)] <- 1

res <- tab %>%
  transmute(
    chr   = .data[[colnames(tab)[1]]],
    start = as.integer(.data[[colnames(tab)[2]]]),
    end   = as.integer(.data[[colnames(tab)[3]]]),
    Veh_mean   = Veh_mean,
    Tegto_mean = Tegto_mean,
    mean_signal = mean_signal,
    delta = delta,
    log2FC = log2_fc,
    pval = pval
  ) %>%
  filter(!is.na(chr), !is.na(start), !is.na(end)) %>%
  mutate(
    class = case_when(
      pval < 0.05 & delta > 0 ~ "GAIN",
      pval < 0.05 & delta < 0 ~ "LOSS",
      TRUE ~ "NS"
    ),
    class_strict = case_when(
      pval < 0.05 & log2FC >= 0.5  ~ "GAIN_strong",
      pval < 0.05 & log2FC <= -0.5 ~ "LOSS_strong",
      TRUE ~ "other"
    )
  )

write.table(
  res,
  file = file.path(out_dir, "DU145_H3K27ac_multibwsummary_window_stats.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

gain_bed <- res %>%
  filter(class == "GAIN") %>%
  arrange(desc(delta), desc(log2FC)) %>%
  select(chr, start, end)

loss_bed <- res %>%
  filter(class == "LOSS") %>%
  arrange(delta, log2FC) %>%
  select(chr, start, end)

gain_strict_bed <- res %>%
  filter(class_strict == "GAIN_strong") %>%
  arrange(desc(delta), desc(log2FC)) %>%
  select(chr, start, end)

loss_strict_bed <- res %>%
  filter(class_strict == "LOSS_strong") %>%
  arrange(delta, log2FC) %>%
  select(chr, start, end)

write.table(gain_bed,
            file = file.path(out_dir, "DU145_H3K27ac_GAIN_rawP0.05.bed"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

write.table(loss_bed,
            file = file.path(out_dir, "DU145_H3K27ac_LOSS_rawP0.05.bed"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

write.table(gain_strict_bed,
            file = file.path(out_dir, "DU145_H3K27ac_GAIN_strong.bed"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

write.table(loss_strict_bed,
            file = file.path(out_dir, "DU145_H3K27ac_LOSS_strong.bed"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

cat("GAIN:", nrow(gain_bed), "\n")
cat("LOSS:", nrow(loss_bed), "\n")
cat("GAIN_strong:", nrow(gain_strict_bed), "\n")
cat("LOSS_strong:", nrow(loss_strict_bed), "\n")

cat(sprintf("mean Veh = %.4f\n", mean(res$Veh_mean, na.rm = TRUE)))
cat(sprintf("mean Tegto = %.4f\n", mean(res$Tegto_mean, na.rm = TRUE)))
cat(sprintf("median delta (Tegto - Veh) = %.4f\n", median(res$delta, na.rm = TRUE)))
cat(sprintf("fraction delta > 0 = %.2f%%\n", 100 * mean(res$delta > 0, na.rm = TRUE)))
