#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=16G
#SBATCH -t 03:00:00
#SBATCH -J MCF7_dACdME3
#SBATCH -o logs/MCF7_dACdME3.%j.out
#SBATCH -e logs/MCF7_dACdME3.%j.err

set -euo pipefail

cd /home/cc452/sicinskilab/cc452/MCF7_H3K27me3

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate rplot_env
set -u

cat > scripts/21_deltaAC_vs_deltaME3_quadrants.R <<'RSCRIPT'
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(readr)
  library(scales)
  library(patchwork)
})

# =========================================================
# INPUT
# =========================================================
matrix_gz <- "downstream/H3K27ac_H3K27me3_combined_matrix/matrix_combined_H3K27ac_H3K27me3_center_6kb.gz"

out_tsv   <- "downstream/H3K27ac_H3K27me3_combined_matrix/MCF7_combinedRegions_deltaAC_deltaME3_centerPM500bp.tsv"
out_txt   <- "downstream/H3K27ac_H3K27me3_combined_matrix/MCF7_combinedRegions_deltaAC_deltaME3_centerPM500bp_summary.txt"
out_pdf   <- "downstream/H3K27ac_H3K27me3_combined_matrix/MCF7_combinedRegions_deltaAC_deltaME3_centerPM500bp_scatter.pdf"
out_png   <- "downstream/H3K27ac_H3K27me3_combined_matrix/MCF7_combinedRegions_deltaAC_deltaME3_centerPM500bp_scatter.png"

raw_samples <- c(
  "H3K27ac_Veh1", "H3K27ac_Veh2", "H3K27ac_Veh3",
  "H3K27ac_Tegto1", "H3K27ac_Tegto2", "H3K27ac_Tegto3",
  "H3K27me3_Veh1", "H3K27me3_Veh2",
  "H3K27me3_Tegto1", "H3K27me3_Tegto2"
)

CENTER_BP <- 500

# quadrant cutoffs on absolute delta
DELTA_CUT_AC  <- 0
DELTA_CUT_ME3 <- 0

OUT_W <- 8.2
OUT_H <- 9.0
DPI   <- 600

# =========================================================
# HELPERS
# =========================================================
read_computeMatrix_gz <- function(f) {
  con <- gzfile(f, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)

  header_idx <- which(startsWith(lines, "@") | startsWith(lines, "#"))
  data_lines <- lines[setdiff(seq_along(lines), header_idx)]
  data_lines <- data_lines[nzchar(data_lines)]
  if (length(data_lines) == 0) stop("No data lines found in: ", f)

  tmp <- tempfile(fileext = ".tsv")
  writeLines(data_lines, tmp)

  df <- read.delim(tmp, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE)
  hdr <- lines[header_idx]
  list(df = df, header = hdr)
}

parse_params_from_header <- function(header_lines) {
  txt <- paste(header_lines, collapse = " ")
  get_int <- function(pattern) {
    m <- stringr::str_match(txt, pattern)
    if (!is.na(m[1,2])) as.numeric(m[1,2]) else NA_real_
  }
  list(
    up   = get_int("upstream\\D+(\\d+)"),
    down = get_int("downstream\\D+(\\d+)"),
    bin  = get_int("bin\\w*\\D+(\\d+)")
  )
}

fmt_pct <- function(x) sprintf("%.1f%%", x)

# =========================================================
# READ MATRIX
# =========================================================
x <- read_computeMatrix_gz(matrix_gz)
df_raw <- x$df
hdr    <- x$header

stopifnot(ncol(df_raw) > 6)

vals_num <- as.matrix(df_raw[, 7:ncol(df_raw), drop = FALSE])
suppressWarnings(storage.mode(vals_num) <- "numeric")

n_samples <- length(raw_samples)
total_bin_cols <- ncol(vals_num)

if (total_bin_cols %% n_samples != 0) {
  stop("Total signal columns (", total_bin_cols,
       ") not divisible by n_samples (", n_samples, ").")
}

n_bins <- total_bin_cols / n_samples
n_regions <- nrow(vals_num)

p <- parse_params_from_header(hdr)
UP_bp   <- p$up
DOWN_bp <- p$down
BIN_bp  <- p$bin

if (!is.finite(BIN_bp)) BIN_bp <- 1
if (!is.finite(UP_bp) || !is.finite(DOWN_bp)) {
  total_bp <- n_bins * BIN_bp
  UP_bp <- total_bp / 2
  DOWN_bp <- total_bp / 2
}

cat("Parsed matrix:\n")
cat("  regions =", n_regions, "\n")
cat("  bins    =", n_bins, "\n")
cat("  up      =", UP_bp, "\n")
cat("  down    =", DOWN_bp, "\n")
cat("  bin     =", BIN_bp, "\n")

x_bp <- seq(-UP_bp, DOWN_bp - BIN_bp, by = BIN_bp) + (BIN_bp / 2)
x_bp <- x_bp[seq_len(n_bins)]

center_idx <- which(x_bp >= -CENTER_BP & x_bp <= CENTER_BP)
cat("Using center window:", -CENTER_BP, "to", CENTER_BP, "bp\n")
cat("Bins in center window:", length(center_idx), "\n")

if (length(center_idx) == 0) {
  stop("No bins found in center +/- ", CENTER_BP, " bp window.")
}

# =========================================================
# COLLAPSE EACH SAMPLE TO REGION-LEVEL CENTER VALUE
# =========================================================
sample_region_means <- sapply(seq_len(n_samples), function(i) {
  idx_all <- ((i - 1) * n_bins + 1):(i * n_bins)
  idx_use <- idx_all[center_idx]
  rowMeans(vals_num[, idx_use, drop = FALSE], na.rm = TRUE)
})

colnames(sample_region_means) <- raw_samples
sample_region_means <- as.data.frame(sample_region_means)

# =========================================================
# REGION-LEVEL DELTAS
# =========================================================
dat <- sample_region_means %>%
  transmute(
    ac_veh_mean = rowMeans(across(c(H3K27ac_Veh1, H3K27ac_Veh2, H3K27ac_Veh3)), na.rm = TRUE),
    ac_teg_mean = rowMeans(across(c(H3K27ac_Tegto1, H3K27ac_Tegto2, H3K27ac_Tegto3)), na.rm = TRUE),
    me3_veh_mean = rowMeans(across(c(H3K27me3_Veh1, H3K27me3_Veh2)), na.rm = TRUE),
    me3_teg_mean = rowMeans(across(c(H3K27me3_Tegto1, H3K27me3_Tegto2)), na.rm = TRUE)
  ) %>%
  mutate(
    delta_ac  = ac_teg_mean  - ac_veh_mean,
    delta_me3 = me3_teg_mean - me3_veh_mean,
    quadrant = case_when(
      delta_ac  >  DELTA_CUT_AC  & delta_me3 < -DELTA_CUT_ME3 ~ "ac up / me3 down",
      delta_ac  >  DELTA_CUT_AC  & delta_me3 >= -DELTA_CUT_ME3 ~ "ac up / me3 up-or-flat",
      delta_ac <= DELTA_CUT_AC   & delta_me3 < -DELTA_CUT_ME3 ~ "ac down-or-flat / me3 down",
      TRUE ~ "ac down-or-flat / me3 up-or-flat"
    ),
    quadrant = factor(
      quadrant,
      levels = c(
        "ac up / me3 down",
        "ac up / me3 up-or-flat",
        "ac down-or-flat / me3 down",
        "ac down-or-flat / me3 up-or-flat"
      )
    )
  )

write_tsv(dat, out_tsv)

# =========================================================
# SUMMARY
# =========================================================
quad_tbl <- dat %>%
  count(quadrant, name = "n") %>%
  mutate(
    pct = 100 * n / sum(n),
    label = paste0(comma(n), " (", fmt_pct(pct), ")")
  )

sp_res <- cor.test(
  dat$delta_ac,
  dat$delta_me3,
  method = "spearman",
  exact = FALSE
)

summary_lines <- c(
  paste("n regions:", nrow(dat)),
  paste("CENTER_BP:", CENTER_BP),
  paste("DELTA_CUT_AC:", DELTA_CUT_AC),
  paste("DELTA_CUT_ME3:", DELTA_CUT_ME3),
  "",
  "Quadrant counts and percentages:",
  capture.output(print(quad_tbl, n = Inf, width = Inf)),
  "",
  paste("Spearman rho:", round(unname(sp_res$estimate), 4)),
  paste("Spearman p:", format(sp_res$p.value, scientific = TRUE, digits = 3))
)

writeLines(summary_lines, out_txt)

cat(paste(summary_lines, collapse = "\n"), "\n")

# =========================================================
# PLOTS
# =========================================================
x_lim <- quantile(abs(dat$delta_ac), 0.995, na.rm = TRUE)
y_lim <- quantile(abs(dat$delta_me3), 0.995, na.rm = TRUE)
x_lim <- ceiling(x_lim * 10) / 10
y_lim <- ceiling(y_lim * 10) / 10

quad_cols <- c(
  "ac up / me3 down" = "darkgreen",
  "ac up / me3 up-or-flat" = "red2",
  "ac down-or-flat / me3 down" = "blue2",
  "ac down-or-flat / me3 up-or-flat" = "grey70"
)

subtitle_txt <- paste0(
  "Spearman rho = ", sprintf("%.3f", unname(sp_res$estimate)),
  ", p = ", format(sp_res$p.value, scientific = TRUE, digits = 3)
)

p_scatter <- ggplot(dat, aes(x = delta_ac, y = delta_me3, color = quadrant)) +
  geom_hline(yintercept = c(-DELTA_CUT_ME3, 0), linewidth = c(0.35, 0.45), color = c("grey75", "grey35")) +
  geom_vline(xintercept = c(DELTA_CUT_AC, 0), linewidth = c(0.35, 0.45), color = c("grey75", "grey35")) +
  geom_point(size = 0.65, alpha = 0.45) +
  scale_color_manual(values = quad_cols, drop = FALSE) +
  coord_cartesian(
    xlim = c(-x_lim, x_lim),
    ylim = c(-y_lim, y_lim),
    expand = FALSE
  ) +
  labs(
    title = "Combined regions: delta H3K27ac vs delta H3K27me3",
    subtitle = subtitle_txt,
    x = expression(Delta*"H3K27ac signal (Tegto - Veh, center "*pm*"500 bp)"),
    y = expression(Delta*"H3K27me3 signal (Tegto - Veh, center "*pm*"500 bp)"),
    color = NULL
  ) +
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(size = 18, face = "bold"),
    plot.subtitle = element_text(size = 12),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, color = "black"),
    legend.position = "right",
    legend.text = element_text(size = 12)
  )

p_bar <- ggplot(quad_tbl, aes(x = quadrant, y = pct, fill = quadrant)) +
  geom_col(width = 0.8) +
  geom_text(aes(label = label), vjust = -0.25, size = 4) +
  scale_fill_manual(values = quad_cols, guide = "none") +
  scale_y_continuous(
    limits = c(0, max(quad_tbl$pct) * 1.18),
    labels = function(x) paste0(round(x), "%")
  ) +
  labs(
    title = "Quadrant percentages",
    x = NULL,
    y = "% regions"
  ) +
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(size = 17, face = "bold"),
    axis.text.x = element_text(size = 11, angle = 20, hjust = 1, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, color = "black")
  )

combined <- p_scatter / p_bar + plot_layout(heights = c(1.35, 0.9))

ggsave(out_pdf, combined, width = OUT_W, height = OUT_H, device = cairo_pdf)
ggsave(out_png, combined, width = OUT_W, height = OUT_H, dpi = DPI)

cat("Wrote:\n")
cat("  ", out_tsv, "\n")
cat("  ", out_txt, "\n")
cat("  ", out_pdf, "\n")
cat("  ", out_png, "\n")
RSCRIPT

Rscript scripts/21_deltaAC_vs_deltaME3_quadrants.R
