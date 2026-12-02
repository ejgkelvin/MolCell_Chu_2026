suppressPackageStartupMessages({
  library(RColorBrewer)
})

matrix_gz <- "TSS_plots_corrected_CellStyle/DU145_pSTAT1_allTSS_3vs3.mat.gz"

sample_labels <- c(
  "Veh_1", "Veh_2", "Veh_3",
  "Tegto_1", "Tegto_2", "Tegto_3"
)

out_pdf <- "TSS_plots_corrected_CellStyle/DU145_pSTAT1_allTSS_3vs3.profile_plus_heatmap.RASTER.pdf"
out_png <- "TSS_plots_corrected_CellStyle/DU145_pSTAT1_allTSS_3vs3.profile_plus_heatmap.RASTER.png"

UP_bp <- 2000
DOWN_bp <- 2000
BIN_bp <- 20
DPI <- 600

ZMIN <- 0
ZMAX <- NULL
PROFILE_YMAX <- NULL

PROFILE_H <- 1.7
HEATMAP_H <- 5.2
TOTAL_W <- 11
TOTAL_H <- PROFILE_H + HEATMAP_H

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

  read.delim(
    tmp,
    header = FALSE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

message("Reading computeMatrix file...")
df_raw <- read_computeMatrix_gz(matrix_gz)

if (ncol(df_raw) <= 6) {
  stop("computeMatrix file has <=6 columns; no signal matrix found.")
}

message("Converting signal columns to numeric matrix...")
vals <- as.matrix(df_raw[, 7:ncol(df_raw), drop = FALSE])
suppressWarnings(storage.mode(vals) <- "numeric")

n_regions <- nrow(vals)
n_samples <- length(sample_labels)
total_bin_cols <- ncol(vals)

if (total_bin_cols %% n_samples != 0) {
  stop("Total signal columns not divisible by sample number.")
}

n_bins <- total_bin_cols / n_samples

x_bp <- seq(-UP_bp, DOWN_bp - BIN_bp, by = BIN_bp) + BIN_bp / 2
x_kb <- x_bp[seq_len(n_bins)] / 1000

message("n_regions = ", n_regions)
message("n_bins = ", n_bins)

# Sort TSS by mean signal across all samples/bins.
message("Sorting TSS rows by total mean signal...")
row_score <- rowMeans(vals, na.rm = TRUE)
ord <- order(row_score, decreasing = TRUE)

# Estimate ZMAX from all values.
if (is.null(ZMAX)) {
  v <- as.vector(vals)
  v <- v[is.finite(v)]
  ZMAX <- as.numeric(quantile(v, 0.99, names = FALSE, na.rm = TRUE))
  ZMAX <- ceiling(ZMAX * 10) / 10
}

# Compute profiles without long-format expansion.
message("Computing average profiles...")
profiles <- matrix(NA_real_, nrow = n_bins, ncol = n_samples)
colnames(profiles) <- sample_labels

for (i in seq_len(n_samples)) {
  col_idx <- ((i - 1) * n_bins + 1):(i * n_bins)
  m <- vals[ord, col_idx, drop = FALSE]
  profiles[, i] <- colMeans(m, na.rm = TRUE)
}

if (is.null(PROFILE_YMAX)) {
  PROFILE_YMAX <- ceiling(max(profiles, na.rm = TRUE) * 1.15 * 10) / 10
}

message("ZMAX = ", ZMAX)
message("PROFILE_YMAX = ", PROFILE_YMAX)

heat_cols <- colorRampPalette(RColorBrewer::brewer.pal(9, "OrRd"))(256)

signal_to_col <- function(x, zmin, zmax, cols) {
  x[x < zmin] <- zmin
  x[x > zmax] <- zmax
  idx <- floor((x - zmin) / (zmax - zmin) * (length(cols) - 1)) + 1
  idx[!is.finite(idx)] <- 1
  idx[idx < 1] <- 1
  idx[idx > length(cols)] <- length(cols)
  cols[idx]
}

draw_plot <- function() {
  layout_mat <- rbind(1:6, 7:12)
  layout(layout_mat, heights = c(PROFILE_H, HEATMAP_H))

  par(
    oma = c(3.5, 4.2, 1.0, 1.0),
    mar = c(0.8, 0.8, 1.8, 0.8),
    xaxs = "i",
    yaxs = "i"
  )

  for (i in seq_len(n_samples)) {
    sample <- sample_labels[i]
    line_col <- ifelse(grepl("^Veh", sample), "#104E8B", "#EE2C2C")

    plot(
      x_kb, profiles[, i],
      type = "l",
      lwd = 2,
      col = line_col,
      ylim = c(0, PROFILE_YMAX),
      xlim = c(-2, 2),
      axes = FALSE,
      xlab = "",
      ylab = "",
      main = sample,
      cex.main = 1.1
    )

    box(lwd = 1)
    axis(2, las = 1, cex.axis = 0.8)

    if (i == 1) {
      mtext("pSTAT1 signal", side = 2, line = 2.6, cex = 1.0)
    }
  }

  for (i in seq_len(n_samples)) {
    col_idx <- ((i - 1) * n_bins + 1):(i * n_bins)
    m <- vals[ord, col_idx, drop = FALSE]

    # Convert matrix directly to color matrix.
    col_mat <- matrix(
      signal_to_col(as.vector(m), ZMIN, ZMAX, heat_cols),
      nrow = nrow(m),
      ncol = ncol(m)
    )

    # image expects matrix with x/y orientation; transpose after reversing rows.
    image(
      x = x_kb,
      y = seq_len(n_regions),
      z = t(col_mat[nrow(col_mat):1, ]),
      col = heat_cols,
      axes = FALSE,
      xlab = "",
      ylab = "",
      useRaster = TRUE
    )

    box(lwd = 1)
    axis(1, at = c(-2, 0, 2), labels = c("-2", "TSS", "+2"), cex.axis = 0.9)

    if (i == 1) {
      mtext("All TSS", side = 2, line = 2.2, cex = 1.0)
    }
  }

  mtext("Distance from TSS (kb)", side = 1, outer = TRUE, line = 2.2, cex = 1.1)
}

message("Writing PDF...")
pdf(out_pdf, width = TOTAL_W, height = TOTAL_H, useDingbats = FALSE)
draw_plot()
dev.off()

message("Writing PNG...")
png(out_png, width = TOTAL_W, height = TOTAL_H, units = "in", res = DPI)
draw_plot()
dev.off()

message("Wrote: ", out_pdf)
message("Wrote: ", out_png)
