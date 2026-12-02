#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=48G
#SBATCH -t 06:00:00
#SBATCH -J MCF7_combinedK27_R
#SBATCH -o logs/MCF7_combinedK27_R.%j.out
#SBATCH -e logs/MCF7_combinedK27_R.%j.err

set -euo pipefail

cd /home/cc452/sicinskilab/cc452/MCF7_H3K27me3

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate rplot_env
set -u

cat > scripts/14_replot_combined_H3K27ac_H3K27me3_onO2.R <<'RSCRIPT'
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(RColorBrewer)
  library(patchwork)
  library(scales)
})

# =========================================================
# INPUT
# =========================================================
matrix_gz <- "downstream/H3K27ac_H3K27me3_combined_matrix/matrix_combined_H3K27ac_H3K27me3_center_6kb.gz"

out_pdf <- "MCF7_combined_H3K27ac_H3K27me3_profile_heatmap_individualSamples_sorted.pdf"
out_png <- "MCF7_combined_H3K27ac_H3K27me3_profile_heatmap_individualSamples_sorted.png"

raw_samples <- c(
  "H3K27ac_Veh1", "H3K27ac_Veh2", "H3K27ac_Veh3",
  "H3K27ac_Tegto1", "H3K27ac_Tegto2", "H3K27ac_Tegto3",
  "H3K27me3_Veh1", "H3K27me3_Veh2",
  "H3K27me3_Tegto1", "H3K27me3_Tegto2"
)

ac_samples  <- c("Veh1", "Veh2", "Veh3", "Tegto1", "Tegto2", "Tegto3")
me3_samples <- c("Veh1", "Veh2", "Tegto1", "Tegto2")

PANEL_W_IN   <- 1.55
PROFILE_H_IN <- 2.15
HEATMAP_H_IN <- 4.30
DPI <- 600

ZMIN_AC  <- 0
ZMIN_ME3 <- 0
ZMAX_AC  <- NULL
ZMAX_ME3 <- NULL
ZMAX_QUANTILE_AC  <- 0.99
ZMAX_QUANTILE_ME3 <- 0.99

PROFILE_YMAX_AC  <- NULL
PROFILE_YMAX_ME3 <- NULL

COL_VEH   <- "dodgerblue4"
COL_TEGTO <- "red2"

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
    if (!is.na(m[1, 2])) as.numeric(m[1, 2]) else NA_real_
  }

  list(
    up   = get_int("upstream\\D+(\\d+)"),
    down = get_int("downstream\\D+(\\d+)"),
    bin  = get_int("bin\\w*\\D+(\\d+)")
  )
}

sample_to_color <- function(lbl) {
  ifelse(grepl("^Veh", lbl), COL_VEH, COL_TEGTO)
}

make_block <- function(arr_block, x_kb, ord, title_text, y_title,
                       zmin, zmax, zmax_quantile, profile_ymax = NULL,
                       heat_cols) {

  n_regions <- dim(arr_block)[1]
  n_bins    <- dim(arr_block)[2]
  samples   <- dimnames(arr_block)[[3]]

  if (is.null(zmax)) {
    v <- as.vector(arr_block)
    v <- v[is.finite(v)]
    zmax <- as.numeric(quantile(v, zmax_quantile, names = FALSE))
    zmax <- ceiling(zmax * 10) / 10
  }

  prof_mat <- sapply(samples, function(s) colMeans(arr_block[ord, , s], na.rm = TRUE))

  profile_df <- data.frame(
    x_kb   = rep(x_kb, times = length(samples)),
    Sample = rep(samples, each = length(x_kb)),
    Signal = as.vector(prof_mat),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      Sample = factor(Sample, levels = samples),
      Color  = sample_to_color(as.character(Sample))
    )

  if (is.null(profile_ymax)) {
    vv <- profile_df$Signal
    vv <- vv[is.finite(vv)]
    profile_ymax <- as.numeric(quantile(vv, 0.995, names = FALSE))
    profile_ymax <- ceiling(profile_ymax * 10) / 10
  }

  heat_df_list <- vector("list", length(samples))
  for (i in seq_along(samples)) {
    s <- samples[i]
    m <- arr_block[ord, , s]
    heat_df_list[[i]] <- data.frame(
      Sample = s,
      y      = rep(seq_len(n_regions), times = n_bins),
      x_kb   = rep(x_kb, each = n_regions),
      Signal = as.vector(m),
      stringsAsFactors = FALSE
    )
  }

  heat_df <- bind_rows(heat_df_list) %>%
    mutate(Sample = factor(Sample, levels = samples))

  p_prof <- ggplot(profile_df, aes(x = x_kb, y = Signal)) +
    geom_line(aes(color = Color), linewidth = 0.95) +
    scale_color_identity() +
    coord_cartesian(ylim = c(0, profile_ymax), expand = FALSE) +
    facet_wrap(~Sample, nrow = 1, strip.position = "top") +
    labs(
      title = title_text,
      x = NULL,
      y = y_title
    ) +
    theme_classic(base_size = 16) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text = element_text(size = 14, face = "bold", color = "black"),
      strip.placement = "outside",
      axis.text = element_text(size = 13, color = "black"),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 15, color = "black"),
      plot.title = element_text(size = 18, face = "bold", hjust = 0),
      plot.margin = margin(4, 4, 2, 4),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
    )

  p_heat <- ggplot(heat_df, aes(x = x_kb, y = y, fill = Signal)) +
    geom_raster() +
    facet_wrap(~Sample, nrow = 1, strip.position = "top") +
    scale_fill_gradientn(
      colors = heat_cols,
      limits = c(zmin, zmax),
      oob = scales::squish
    ) +
    scale_y_reverse(expand = c(0, 0)) +
    labs(
      x = "Distance to center (kb)",
      y = NULL
    ) +
    theme_classic(base_size = 16) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      strip.background = element_blank(),
      strip.text = element_blank(),
      axis.text.x = element_text(size = 13, color = "black"),
      legend.position = "right",
      legend.title = element_blank(),
      plot.margin = margin(2, 4, 4, 4),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
    )

  list(
    profile_plot = p_prof,
    heatmap_plot = p_heat,
    zmax = zmax,
    profile_ymax = profile_ymax
  )
}

# =========================================================
# READ MATRIX
# =========================================================
x <- read_computeMatrix_gz(matrix_gz)
df_raw <- x$df
hdr <- x$header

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
x_kb <- x_bp / 1000

arr_raw <- array(
  vals_num,
  dim = c(n_regions, n_bins, n_samples),
  dimnames = list(NULL, NULL, raw_samples)
)

# =========================================================
# SPLIT INTO AC / ME3 BLOCKS, KEEP INDIVIDUAL SAMPLES
# =========================================================
arr_ac <- arr_raw[, , c(
  "H3K27ac_Veh1", "H3K27ac_Veh2", "H3K27ac_Veh3",
  "H3K27ac_Tegto1", "H3K27ac_Tegto2", "H3K27ac_Tegto3"
), drop = FALSE]
dimnames(arr_ac)[[3]] <- ac_samples

arr_me3 <- arr_raw[, , c(
  "H3K27me3_Veh1", "H3K27me3_Veh2",
  "H3K27me3_Tegto1", "H3K27me3_Tegto2"
), drop = FALSE]
dimnames(arr_me3)[[3]] <- me3_samples

# =========================================================
# SHARED ROW ORDER: strongest overall signal at top
# =========================================================
row_score <- rowMeans(matrix(arr_raw, nrow = n_regions), na.rm = TRUE)
ord <- order(row_score, decreasing = TRUE)

# =========================================================
# COLOR PALETTES
# =========================================================
heat_cols_ac <- colorRampPalette(RColorBrewer::brewer.pal(9, "OrRd"))(256)

heat_cols_me3 <- colorRampPalette(c(
  "#FFFFFF",
  "#EAF2FB",
  "#C6DBEF",
  "#6BAED6",
  "#2171B5",
  "#084594"
))(256)

# =========================================================
# BUILD PLOTS
# =========================================================
ac_block <- make_block(
  arr_block = arr_ac,
  x_kb = x_kb,
  ord = ord,
  title_text = "Combined H3K27ac/H3K27me3 regions — H3K27ac",
  y_title = "H3K27ac signal (CPM)",
  zmin = ZMIN_AC,
  zmax = ZMAX_AC,
  zmax_quantile = ZMAX_QUANTILE_AC,
  profile_ymax = PROFILE_YMAX_AC,
  heat_cols = heat_cols_ac
)

me3_block <- make_block(
  arr_block = arr_me3,
  x_kb = x_kb,
  ord = ord,
  title_text = "Combined H3K27ac/H3K27me3 regions — H3K27me3",
  y_title = "H3K27me3 signal (CPM)",
  zmin = ZMIN_ME3,
  zmax = ZMAX_ME3,
  zmax_quantile = ZMAX_QUANTILE_ME3,
  profile_ymax = PROFILE_YMAX_ME3,
  heat_cols = heat_cols_me3
)

cat("Using ZMAX_AC  =", ac_block$zmax, "\n")
cat("Using ZMAX_ME3 =", me3_block$zmax, "\n")

combined <- wrap_plots(
  ac_block$profile_plot,
  ac_block$heatmap_plot,
  me3_block$profile_plot,
  me3_block$heatmap_plot,
  ncol = 1,
  heights = c(PROFILE_H_IN, HEATMAP_H_IN, PROFILE_H_IN, HEATMAP_H_IN)
)

TOTAL_W_IN <- PANEL_W_IN * max(length(ac_samples), length(me3_samples))
TOTAL_H_IN <- PROFILE_H_IN + HEATMAP_H_IN + PROFILE_H_IN + HEATMAP_H_IN

ggsave(out_pdf, combined, width = TOTAL_W_IN, height = TOTAL_H_IN, units = "in", device = cairo_pdf)
ggsave(out_png, combined, width = TOTAL_W_IN, height = TOTAL_H_IN, units = "in", dpi = DPI)

cat("Wrote:\n")
cat("  ", out_pdf, "\n")
cat("  ", out_png, "\n")
RSCRIPT

Rscript scripts/14_replot_combined_H3K27ac_H3K27me3_onO2.R
