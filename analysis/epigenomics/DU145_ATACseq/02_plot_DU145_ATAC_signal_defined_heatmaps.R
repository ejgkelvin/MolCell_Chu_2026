suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(patchwork)
})

read_deeptools_matrix <- function(gzfile, sample_labels) {
  con <- gzfile(gzfile, open = "rt")
  on.exit(close(con))

  lines <- readLines(con)
  lines <- lines[!grepl("^@", lines)]

  tf <- tempfile(fileext = ".tsv")
  writeLines(lines, tf)
  dt <- fread(tf, header = FALSE, sep = "\t")
  unlink(tf)

  mat <- as.data.frame(dt)

  n_meta <- 6
  n_bins_total <- ncol(mat) - n_meta
  n_samples <- length(sample_labels)
  if (n_bins_total %% n_samples != 0) {
    stop("n_bins_total is not divisible by n_samples")
  }

  n_bins <- n_bins_total / n_samples
  sig <- mat[, (n_meta + 1):ncol(mat), drop = FALSE]

  list(sig = sig, n_bins = n_bins, n_samples = n_samples)
}

make_long_df <- function(obj, sample_labels, span_kb = 2) {
  n_bins <- obj$n_bins
  sig <- obj$sig
  xs <- seq(-span_kb, span_kb, length.out = n_bins)

  prof_list <- vector("list", length(sample_labels))
  hm_list   <- vector("list", length(sample_labels))

  for (i in seq_along(sample_labels)) {
    cols <- ((i - 1) * n_bins + 1):(i * n_bins)
    m <- as.matrix(sig[, cols, drop = FALSE])

    prof_list[[i]] <- data.frame(
      sample = sample_labels[i],
      x = xs,
      y = colMeans(m, na.rm = TRUE)
    )

    hm <- as.data.frame(m)
    colnames(hm) <- paste0("bin", seq_len(n_bins))
    hm$row_id <- seq_len(nrow(hm))

    hm_long <- hm %>%
      pivot_longer(
        cols = starts_with("bin"),
        names_to = "bin",
        values_to = "signal"
      ) %>%
      mutate(
        bin = as.integer(sub("^bin", "", bin)),
        x = xs[bin],
        sample = sample_labels[i]
      )

    hm_list[[i]] <- hm_long
  }

  list(
    profile = bind_rows(prof_list),
    heatmap = bind_rows(hm_list)
  )
}

plot_block <- function(long_df, title_text, ylab_text, heat_limits, profile_limits) {
  prof_df <- long_df$profile
  hm_df   <- long_df$heatmap

  prof_df$sample <- factor(prof_df$sample, levels = unique(prof_df$sample))
  hm_df$sample   <- factor(hm_df$sample, levels = unique(hm_df$sample))

  hm_df <- hm_df %>%
    mutate(signal_cap = pmax(heat_limits[1], pmin(signal, heat_limits[2])))

  p_prof <- ggplot(prof_df, aes(x = x, y = y, color = sample, group = sample)) +
    geom_line(linewidth = 1.0) +
    facet_wrap(~sample, nrow = 1, scales = "fixed") +
    scale_x_continuous(breaks = c(-1, 0, 1)) +
    scale_y_continuous(
      limits = profile_limits,
      breaks = pretty(profile_limits, n = 4),
      expand = c(0, 0)
    ) +
    scale_color_manual(values = c(
      "DMSO1"  = "#2b6cb0",
      "DMSO2"  = "#2b6cb0",
      "DMSO3"  = "#2b6cb0",
      "Tegto1" = "#ef4444",
      "Tegto2" = "#ef4444",
      "Tegto3" = "#ef4444"
    )) +
    labs(
      title = title_text,
      x = NULL,
      y = ylab_text
    ) +
    theme_bw(base_size = 16) +
    theme(
      panel.grid = element_blank(),
      strip.background = element_blank(),
      strip.text = element_blank(),
      legend.position = "none",
      axis.title.x = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )

  p_hm <- ggplot(hm_df, aes(x = x, y = -row_id, fill = signal_cap)) +
    geom_raster() +
    facet_wrap(~sample, nrow = 1) +
    scale_x_continuous(breaks = c(-2, -1, 0, 1, 2)) +
    scale_fill_gradient(
      low = "ivory2",
      high = "darkred",
      limits = heat_limits,
      oob = scales::squish
    ) +
    labs(
      x = "Distance to center (kb)",
      y = NULL,
      fill = NULL
    ) +
    theme_bw(base_size = 16) +
    theme(
      panel.grid = element_blank(),
      strip.background = element_blank(),
      strip.text = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      legend.position = "right"
    )

  wrap_elements(full = (p_prof / p_hm + plot_layout(ncol = 1, heights = c(1, 2.6))))
}

sample_labels <- c("DMSO1", "DMSO2", "DMSO3", "Tegto1", "Tegto2", "Tegto3")

up_gz   <- "12_signal_defined_heatmaps/DU145_ATAC_Tegto_signal_defined_UP.matrix.gz"
down_gz <- "12_signal_defined_heatmaps/DU145_ATAC_Tegto_signal_defined_DOWN.matrix.gz"

out_pdf <- "12_signal_defined_heatmaps/DU145_ATAC_Tegto_signal_defined_UP_DOWN_heatmap.UPprof0to2.pdf"
out_png <- "12_signal_defined_heatmaps/DU145_ATAC_Tegto_signal_defined_UP_DOWN_heatmap.UPprof0to2.png"

up_obj   <- read_deeptools_matrix(up_gz, sample_labels)
down_obj <- read_deeptools_matrix(down_gz, sample_labels)

up_long   <- make_long_df(up_obj, sample_labels, span_kb = 2)
down_long <- make_long_df(down_obj, sample_labels, span_kb = 2)

# separate heatmap scales
up_heat_limits   <- c(0, unname(quantile(up_long$heatmap$signal,   0.99, na.rm = TRUE)))
down_heat_limits <- c(0, unname(quantile(down_long$heatmap$signal, 0.99, na.rm = TRUE)))

# profile scales
up_profile_limits <- c(0, 2)
down_profile_upper <- max(down_long$profile$y, na.rm = TRUE) * 1.02
down_profile_limits <- c(0, down_profile_upper)

cat("UP heatmap limits:\n")
print(up_heat_limits)
cat("DOWN heatmap limits:\n")
print(down_heat_limits)
cat("UP profile limits:\n")
print(up_profile_limits)
cat("DOWN profile limits:\n")
print(down_profile_limits)

p_up <- plot_block(
  up_long,
  title_text = "DU145 ATAC-seq – signal-defined UP",
  ylab_text = "ATAC signal (CPM)",
  heat_limits = up_heat_limits,
  profile_limits = up_profile_limits
)

p_down <- plot_block(
  down_long,
  title_text = "DU145 ATAC-seq – signal-defined DOWN",
  ylab_text = "ATAC signal (CPM)",
  heat_limits = down_heat_limits,
  profile_limits = down_profile_limits
)

p_all <- p_up / p_down + plot_layout(ncol = 1, heights = c(1, 1))

ggsave(out_pdf, p_all, width = 12, height = 14, device = cairo_pdf)
ggsave(out_png, p_all, width = 12, height = 14, dpi = 600)

cat("Saved:\n")
cat(out_pdf, "\n")
cat(out_png, "\n")
