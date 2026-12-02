args <- commandArgs(trailingOnly = TRUE)
profile_tsv <- args[1]
out_pdf     <- args[2]
out_png     <- args[3]
zmax        <- as.numeric(args[4])
up_bp       <- as.numeric(args[5])
down_bp     <- as.numeric(args[6])
bin_bp      <- as.numeric(args[7])

suppressPackageStartupMessages({
  library(ggplot2)
})

df <- read.delim(profile_tsv, check.names = FALSE)

# deepTools table: first column is x-index; remaining are samples
sample_cols <- colnames(df)[-1]

# Build x (kb) from window/bin; use bin centers
n_bins <- nrow(df)
x_bp <- seq(-up_bp, down_bp - bin_bp, by = bin_bp) + (bin_bp / 2)
x_bp <- x_bp[seq_len(min(length(x_bp), n_bins))]
df <- df[seq_len(length(x_bp)), , drop=FALSE]
df$x_kb <- x_bp / 1000

# Long format (base R; avoid tidyverse)
long_list <- lapply(sample_cols, function(s) {
  data.frame(x_kb = df$x_kb, Sample = s, Signal = df[[s]], stringsAsFactors = FALSE)
})
long <- do.call(rbind, long_list)

# Grouped colors
COL_WT <- "#104E8B"  # dodgerblue4
COL_AA <- "#EE2C2C"  # red2

long$Group <- ifelse(grepl("^WT", long$Sample), "WT",
              ifelse(grepl("^AA", long$Sample), "AA", "Other"))
long$Color <- ifelse(long$Group == "WT", COL_WT,
              ifelse(long$Group == "AA", COL_AA, "grey50"))

# Keep deterministic ordering
long$Sample <- factor(long$Sample, levels = sample_cols)

p <- ggplot(long, aes(x = x_kb, y = Signal, group = Sample, color = Color)) +
  geom_line(linewidth = 0.8) +
  geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_color_identity() +
  scale_x_continuous(
    breaks = c(-2, -1, 0, 1, 2),
    labels = c("-2", "-1", "0", "1", "2"),
    expand = c(0, 0)
  ) +
  coord_cartesian(ylim = c(0, zmax), expand = FALSE) +
  labs(x = NULL, y = "H3K27ac signal") +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 12, color = "black"),
    plot.margin = margin(6, 6, 6, 6)
  )

# PDF
if (capabilities("cairo")) {
  grDevices::cairo_pdf(out_pdf, width = 4.2, height = 4.2)
  print(p)
  dev.off()
} else {
  grDevices::pdf(out_pdf, width = 4.2, height = 4.2, useDingbats = FALSE)
  print(p)
  dev.off()
}

# PNG
if (capabilities("cairo")) {
  grDevices::png(out_png, width = 4.2, height = 4.2, units = "in", res = 600, type = "cairo")
  print(p)
  dev.off()
} else {
  grDevices::png(out_png, width = 4.2, height = 4.2, units = "in", res = 600)
  print(p)
  dev.off()
}
