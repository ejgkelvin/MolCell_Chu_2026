#!/bin/bash
set -euo pipefail

mkdir -p logs TSS_plots_corrected_CellStyle

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

BED="tss_bed/GRCh38.94.protein_coding.transcript_TSS.plusminus2kb.clipped.bed"

MAT="TSS_plots_corrected_CellStyle/DU145_pSTAT1_allTSS_3vs3.mat.gz"
SORTED="TSS_plots_corrected_CellStyle/DU145_pSTAT1_allTSS_3vs3.sorted_regions.bed"

BWS=(
  "bigwig_corrected/DU145_Veh_1.CPM.bw"
  "bigwig_corrected/DU145_Veh_2.CPM.bw"
  "bigwig_corrected/DU145_Veh_3.CPM.bw"
  "bigwig_corrected/DU145_Tegto_1.CPM.bw"
  "bigwig_corrected/DU145_Tegto_2.CPM.bw"
  "bigwig_corrected/DU145_Tegto_3.CPM.bw"
)

LABELS=(
  "Veh_1"
  "Veh_2"
  "Veh_3"
  "Tegto_1"
  "Tegto_2"
  "Tegto_3"
)

[[ -f "$BED" ]] || { echo "Missing BED: $BED"; exit 1; }

for bw in "${BWS[@]}"; do
  [[ -f "$bw" ]] || { echo "Missing bigWig: $bw"; exit 1; }
done

computeMatrix reference-point \
  --referencePoint center \
  -R "$BED" \
  -S "${BWS[@]}" \
  --samplesLabel "${LABELS[@]}" \
  -a 2000 \
  -b 2000 \
  --binSize 20 \
  --skipZeros \
  --missingDataAsZero \
  -p 4 \
  -o "$MAT" \
  --outFileSortedRegions "$SORTED"

# Now use R to make Cell-style stacked profile + heatmap.
conda deactivate
set +u
conda activate rplot_env
set -u

Rscript - <<'RSCRIPT'
suppressPackageStartupMessages({
  library(ggplot2)
  library(RColorBrewer)
  library(grid)
})

matrix_gz <- "TSS_plots_corrected_CellStyle/DU145_pSTAT1_allTSS_3vs3.mat.gz"
sample_labels <- c("Veh_1","Veh_2","Veh_3","Tegto_1","Tegto_2","Tegto_3")

out_pdf <- "TSS_plots_corrected_CellStyle/DU145_pSTAT1_allTSS_3vs3.profile_plus_heatmap.CellStyle.pdf"
out_png <- "TSS_plots_corrected_CellStyle/DU145_pSTAT1_allTSS_3vs3.profile_plus_heatmap.CellStyle.png"

UP_bp <- 2000
DOWN_bp <- 2000
BIN_bp <- 20

DPI <- 600

PANEL_W_IN <- 1.7
PROFILE_H_IN <- 1.8
HEATMAP_H_IN <- 5.0
TOTAL_W_IN <- PANEL_W_IN * length(sample_labels)
TOTAL_H_IN <- PROFILE_H_IN + HEATMAP_H_IN

ZMIN <- 0
ZMAX <- NULL
PROFILE_YMAX <- NULL
SORT_DESC <- TRUE

read_computeMatrix_gz <- function(f) {
  con <- gzfile(f, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)

  header_idx <- which(startsWith(lines, "@") | startsWith(lines, "#"))
  data_lines <- lines[setdiff(seq_along(lines), header_idx)]
  data_lines <- data_lines[nzchar(data_lines)]

  if (length(data_lines) == 0) {
    stop("No data lines found in matrix: ", f)
  }

  tmp <- tempfile(fileext = ".tsv")
  writeLines(data_lines, tmp)

  df <- read.delim(
    tmp,
    header = FALSE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  list(df = df, header = lines[header_idx])
}

x <- read_computeMatrix_gz(matrix_gz)
df_raw <- x$df

if (ncol(df_raw) <= 6) {
  stop("computeMatrix file has <=6 columns; no signal matrix found.")
}

vals_num <- as.matrix(df_raw[, 7:ncol(df_raw), drop = FALSE])
suppressWarnings(storage.mode(vals_num) <- "numeric")

n_samples <- length(sample_labels)
n_regions <- nrow(vals_num)

total_bin_cols <- ncol(vals_num)
if (total_bin_cols %% n_samples != 0) {
  stop("Total signal columns not divisible by sample number.")
}

n_bins <- total_bin_cols / n_samples

x_bp <- seq(-UP_bp, DOWN_bp - BIN_bp, by = BIN_bp) + BIN_bp / 2
x_bp <- x_bp[seq_len(n_bins)]
x_kb <- x_bp / 1000

arr <- array(
  vals_num,
  dim = c(n_regions, n_bins, n_samples),
  dimnames = list(NULL, NULL, sample_labels)
)

if (is.null(ZMAX)) {
  v <- as.vector(arr)
  v <- v[is.finite(v)]
  ZMAX <- as.numeric(quantile(v, 0.99, names = FALSE, na.rm = TRUE))
  ZMAX <- ceiling(ZMAX * 10) / 10
}

if (is.null(PROFILE_YMAX)) {
  profile_tmp <- apply(arr, c(2,3), mean, na.rm = TRUE)
  PROFILE_YMAX <- ceiling(max(profile_tmp, na.rm = TRUE) * 1.15 * 10) / 10
}

message("n_regions = ", n_regions)
message("n_bins = ", n_bins)
message("ZMAX = ", ZMAX)
message("PROFILE_YMAX = ", PROFILE_YMAX)

# Sort all TSS by overall mean signal.
row_score <- rowMeans(matrix(arr, nrow = n_regions), na.rm = TRUE)
ord <- order(row_score, decreasing = SORT_DESC)

# Profile data.
prof_mat <- sapply(sample_labels, function(s) {
  colMeans(arr[ord, , s], na.rm = TRUE)
})

profile_df <- data.frame(
  x_kb = rep(x_kb, times = length(sample_labels)),
  Sample = rep(sample_labels, each = length(x_kb)),
  Signal = as.vector(prof_mat),
  stringsAsFactors = FALSE
)

profile_df$Sample <- factor(profile_df$Sample, levels = sample_labels)
profile_df$Color <- ifelse(grepl("^Veh", profile_df$Sample), "#104E8B", "#EE2C2C")

# Heatmap data.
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

heat_df <- do.call(rbind, heat_df_list)
heat_df$Sample <- factor(heat_df$Sample, levels = sample_labels)

heat_cols <- colorRampPalette(RColorBrewer::brewer.pal(9, "OrRd"))(256)

profile_plot <- ggplot(profile_df, aes(x = x_kb, y = Signal)) +
  geom_line(aes(color = Color), linewidth = 0.9) +
  scale_color_identity() +
  coord_cartesian(ylim = c(0, PROFILE_YMAX), expand = FALSE) +
  facet_wrap(~Sample, nrow = 1) +
  labs(x = NULL, y = "pSTAT1 signal") +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_blank(),
    axis.text = element_text(size = 14, color = "black"),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 15, color = "black"),
    plot.margin = margin(4, 4, 2, 4),
    panel.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

heatmap_plot <- ggplot(heat_df, aes(x = x_kb, y = y, fill = Signal)) +
  geom_raster() +
  facet_wrap(~Sample, nrow = 1) +
  scale_fill_gradientn(
    colors = heat_cols,
    limits = c(ZMIN, ZMAX),
    oob = scales::squish
  ) +
  scale_y_reverse(expand = c(0, 0)) +
  labs(x = "Distance from TSS (kb)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    strip.background = element_blank(),
    strip.text = element_blank(),
    axis.text.x = element_text(size = 14, color = "black"),
    axis.title.x = element_text(size = 15, color = "black"),
    legend.position = "right",
    legend.title = element_blank(),
    plot.margin = margin(2, 4, 4, 4),
    panel.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

draw_stacked <- function() {
  grid.newpage()
  pushViewport(viewport(
    layout = grid.layout(
      nrow = 2,
      ncol = 1,
      heights = unit(c(PROFILE_H_IN, HEATMAP_H_IN), "in")
    )
  ))

  print(profile_plot, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(heatmap_plot, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
}

pdf(out_pdf, width = TOTAL_W_IN, height = TOTAL_H_IN, useDingbats = FALSE)
draw_stacked()
dev.off()

png(out_png, width = TOTAL_W_IN, height = TOTAL_H_IN, units = "in", res = DPI)
draw_stacked()
dev.off()

message("Wrote: ", out_pdf)
message("Wrote: ", out_png)
RSCRIPT

echo "All-TSS Cell-style stacked heatmap/profile finished."
