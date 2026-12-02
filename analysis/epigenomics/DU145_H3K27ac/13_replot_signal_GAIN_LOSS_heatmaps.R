#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(RColorBrewer)
  library(patchwork)
  library(scales)
})

gain_matrix_gz <- "./07_deeptools_GAIN_signal/DU145_GAIN_signal.matrix.gz"
loss_matrix_gz <- "./07_deeptools_LOSS_signal/DU145_LOSS_signal.matrix.gz"

sample_labels <- c("Veh_1","Veh_2","Veh_3","Tegto_1","Tegto_2","Tegto_3")

out_pdf <- "DU145_H3K27ac_SIGNAL_DEFINED_GAIN_LOSS_heatmaps_replot.pdf"
out_png <- "DU145_H3K27ac_SIGNAL_DEFINED_GAIN_LOSS_heatmaps_replot.png"

PANEL_W_IN   <- 1.9
PROFILE_H_IN <- PANEL_W_IN
HEATMAP_H_IN <- 4.6
DPI <- 600

ZMIN <- 0
ZMAX <- NULL
SORT_DESC_GAIN <- TRUE
SORT_DESC_LOSS <- TRUE
PROFILE_YMAX <- NULL

COL_VEH   <- "dodgerblue4"
COL_TEGTO <- "red2"

read_computeMatrix_gz <- function(f) {
  con <- gzfile(f, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  header_idx <- which(startsWith(lines, "@") | startsWith(lines, "#"))
  data_lines <- lines[setdiff(seq_along(lines), header_idx)]
  data_lines <- data_lines[nzchar(data_lines)]
  tmp <- tempfile(fileext = ".tsv")
  writeLines(data_lines, tmp)
  df <- read.delim(tmp, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE)
  list(df = df, header = lines[header_idx])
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

assign_color <- function(sample) {
  ifelse(grepl("^Veh", sample), COL_VEH, COL_TEGTO)
}

build_panel <- function(matrix_gz, sample_labels, zmin, zmax, sort_desc = TRUE, profile_ymax = NULL) {
  x <- read_computeMatrix_gz(matrix_gz)
  df_raw <- x$df
  hdr <- x$header

  vals_num <- as.matrix(df_raw[, 7:ncol(df_raw), drop = FALSE])
  suppressWarnings(storage.mode(vals_num) <- "numeric")

  n_samples <- length(sample_labels)
  n_regions <- nrow(vals_num)
  total_bin_cols <- ncol(vals_num)
  n_bins <- total_bin_cols / n_samples

  p <- parse_params_from_header(hdr)
  UP_bp <- p$up; DOWN_bp <- p$down; BIN_bp <- p$bin
  if (!is.finite(BIN_bp)) BIN_bp <- 1
  if (!is.finite(UP_bp) || !is.finite(DOWN_bp)) {
    total_bp <- n_bins * BIN_bp
    UP_bp <- total_bp/2
    DOWN_bp <- total_bp/2
  }

  x_bp <- seq(-UP_bp, DOWN_bp - BIN_bp, by = BIN_bp) + (BIN_bp/2)
  x_bp <- x_bp[seq_len(n_bins)]
  x_kb <- x_bp / 1000

  arr <- array(vals_num, dim = c(n_regions, n_bins, n_samples),
               dimnames = list(NULL, NULL, sample_labels))

  row_score <- rowMeans(matrix(arr, nrow = n_regions), na.rm = TRUE)
  ord <- order(row_score, decreasing = sort_desc)

  prof_mat <- sapply(sample_labels, function(s) colMeans(arr[ord, , s], na.rm = TRUE))
  profile_df <- data.frame(
    x_kb = rep(x_kb, times = length(sample_labels)),
    Sample = rep(sample_labels, each = length(x_kb)),
    Signal = as.vector(prof_mat),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      Sample = factor(Sample, levels = sample_labels),
      Color  = assign_color(as.character(Sample))
    )

  if (is.null(profile_ymax)) {
    vv <- profile_df$Signal
    vv <- vv[is.finite(vv)]
    profile_ymax <- as.numeric(quantile(vv, 0.995, names = FALSE))
    profile_ymax <- ceiling(profile_ymax * 10) / 10
  }

  heat_df_list <- vector("list", length(sample_labels))
  for (i in seq_along(sample_labels)) {
    s <- sample_labels[i]
    m <- arr[ord, , s]
    heat_df_list[[i]] <- data.frame(
      Sample = s,
      y = rep(seq_len(n_regions), times = n_bins),
      x_kb = rep(x_kb, each = n_regions),
      Signal = as.vector(m),
      stringsAsFactors = FALSE
    )
  }
  heat_df <- bind_rows(heat_df_list) %>%
    mutate(Sample = factor(Sample, levels = sample_labels))

  heat_cols <- colorRampPalette(RColorBrewer::brewer.pal(9, "OrRd"))(256)

  profile_plot <- ggplot(profile_df, aes(x = x_kb, y = Signal)) +
    geom_line(aes(color = Color), linewidth = 0.9) +
    scale_color_identity() +
    coord_cartesian(ylim = c(0, profile_ymax), expand = FALSE) +
    facet_wrap(~Sample, nrow = 1) +
    labs(x = NULL, y = "H3K27ac signal (CPM)") +
    theme_classic(base_size = 16) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text = element_blank(),
      axis.text = element_text(size = 14, color = "black"),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 16, color = "black"),
      plot.margin = margin(4, 4, 2, 4),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
    )

  heatmap_plot <- ggplot(heat_df, aes(x = x_kb, y = y, fill = Signal)) +
    geom_raster() +
    facet_wrap(~Sample, nrow = 1) +
    scale_fill_gradientn(colors = heat_cols, limits = c(zmin, zmax), oob = scales::squish) +
    scale_y_reverse(expand = c(0, 0)) +
    labs(x = "Distance to center (kb)", y = NULL) +
    theme_classic(base_size = 16) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      strip.background = element_blank(),
      strip.text = element_blank(),
      axis.text.x = element_text(size = 14, color = "black"),
      legend.position = "right",
      legend.title = element_blank(),
      plot.margin = margin(2, 4, 4, 4),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
    )

  list(profile_plot = profile_plot, heatmap_plot = heatmap_plot)
}

if (is.null(ZMAX)) {
  xg <- read_computeMatrix_gz(gain_matrix_gz)$df
  xl <- read_computeMatrix_gz(loss_matrix_gz)$df
  vg <- as.vector(as.matrix(xg[, 7:ncol(xg), drop = FALSE]))
  vl <- as.vector(as.matrix(xl[, 7:ncol(xl), drop = FALSE]))
  v <- c(vg, vl)
  suppressWarnings(storage.mode(v) <- "numeric")
  v <- v[is.finite(v)]
  ZMAX <- as.numeric(quantile(v, 0.99, names = FALSE))
  ZMAX <- ceiling(ZMAX * 10) / 10
}

gain_panel <- build_panel(gain_matrix_gz, sample_labels, ZMIN, ZMAX, SORT_DESC_GAIN, PROFILE_YMAX)
loss_panel <- build_panel(loss_matrix_gz, sample_labels, ZMIN, ZMAX, SORT_DESC_LOSS, PROFILE_YMAX)

gain_prof <- gain_panel$profile_plot +
  ggtitle("DU145 H3K27ac — signal-defined GAIN") +
  theme(plot.title = element_text(size = 18, face = "bold", hjust = 0))
loss_prof <- loss_panel$profile_plot +
  ggtitle("DU145 H3K27ac — signal-defined LOSS") +
  theme(plot.title = element_text(size = 18, face = "bold", hjust = 0))

combined <- patchwork::wrap_plots(
  gain_prof, gain_panel$heatmap_plot,
  loss_prof, loss_panel$heatmap_plot,
  ncol = 1,
  heights = c(PROFILE_H_IN, HEATMAP_H_IN, PROFILE_H_IN, HEATMAP_H_IN)
)

TOTAL_W_IN <- PANEL_W_IN * length(sample_labels)
TOTAL_H_IN <- (PROFILE_H_IN + HEATMAP_H_IN) * 2

ggsave(out_pdf, combined, width = TOTAL_W_IN, height = TOTAL_H_IN, units = "in", device = "pdf")
ggsave(out_png, combined, width = TOTAL_W_IN, height = TOTAL_H_IN, units = "in", dpi = DPI)
