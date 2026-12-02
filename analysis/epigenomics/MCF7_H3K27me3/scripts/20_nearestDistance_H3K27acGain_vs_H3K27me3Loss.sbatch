#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=12G
#SBATCH -t 03:00:00
#SBATCH -J MCF7_nearestK27
#SBATCH -o logs/MCF7_nearestK27.%j.out
#SBATCH -e logs/MCF7_nearestK27.%j.err

set -euo pipefail

cd /home/cc452/sicinskilab/cc452/MCF7_H3K27me3

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env
set -u

OUTDIR="downstream/nearest_distance_acGain_me3Loss"
mkdir -p "${OUTDIR}"

AC_GAIN_BED="downstream/H3K27ac_increased_regions/MCF7_H3K27ac_increased_regions.bed"
ME3_LOSS_BED="downstream/H3K27me3_decreased_regions/MCF7_H3K27me3_decreased_regions.bed"

AC_GAIN_SORT="${OUTDIR}/MCF7_H3K27ac_gain.sorted.bed"
ME3_LOSS_SORT="${OUTDIR}/MCF7_H3K27me3_loss.sorted.bed"

AC_TO_ME3_RAW="${OUTDIR}/MCF7_H3K27acGain_to_nearest_H3K27me3Loss.raw.tsv"
ME3_TO_AC_RAW="${OUTDIR}/MCF7_H3K27me3Loss_to_nearest_H3K27acGain.raw.tsv"

AC_TO_ME3_TSV="${OUTDIR}/MCF7_H3K27acGain_to_nearest_H3K27me3Loss.distances.tsv"
ME3_TO_AC_TSV="${OUTDIR}/MCF7_H3K27me3Loss_to_nearest_H3K27acGain.distances.tsv"

test -s "${AC_GAIN_BED}"
test -s "${ME3_LOSS_BED}"

LC_ALL=C sort -k1,1 -k2,2n "${AC_GAIN_BED}" > "${AC_GAIN_SORT}"
LC_ALL=C sort -k1,1 -k2,2n "${ME3_LOSS_BED}" > "${ME3_LOSS_SORT}"

echo "Counts:"
echo -n "  H3K27ac gain regions: "
wc -l < "${AC_GAIN_SORT}"
echo -n "  H3K27me3 loss regions: "
wc -l < "${ME3_LOSS_SORT}"
echo

# --------------------------------------------------
# A->B nearest
# Columns after closest:
# A_chr A_start A_end B_chr B_start B_end distance
# distance from -d is unsigned bp distance, 0 means overlap
# --------------------------------------------------
bedtools closest \
  -a "${AC_GAIN_SORT}" \
  -b "${ME3_LOSS_SORT}" \
  -d > "${AC_TO_ME3_RAW}"

bedtools closest \
  -a "${ME3_LOSS_SORT}" \
  -b "${AC_GAIN_SORT}" \
  -d > "${ME3_TO_AC_RAW}"

awk 'BEGIN{OFS="\t"; print "chr","start","end","nearest_chr","nearest_start","nearest_end","distance_bp"}
     {print $1,$2,$3,$4,$5,$6,$7}' "${AC_TO_ME3_RAW}" > "${AC_TO_ME3_TSV}"

awk 'BEGIN{OFS="\t"; print "chr","start","end","nearest_chr","nearest_start","nearest_end","distance_bp"}
     {print $1,$2,$3,$4,$5,$6,$7}' "${ME3_TO_AC_RAW}" > "${ME3_TO_AC_TSV}"

echo "Wrote:"
echo "  ${AC_TO_ME3_TSV}"
echo "  ${ME3_TO_AC_TSV}"
echo

# --------------------------------------------------
# Switch to R env for plotting
# --------------------------------------------------
set +u
conda deactivate
conda activate rplot_env
set -u

cat > scripts/20_nearestDistance_H3K27acGain_vs_H3K27me3Loss.R <<'RSCRIPT'
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

outdir <- "downstream/nearest_distance_acGain_me3Loss"

ac_to_me3_file <- file.path(outdir, "MCF7_H3K27acGain_to_nearest_H3K27me3Loss.distances.tsv")
me3_to_ac_file <- file.path(outdir, "MCF7_H3K27me3Loss_to_nearest_H3K27acGain.distances.tsv")

out_stats <- file.path(outdir, "MCF7_H3K27acGain_H3K27me3Loss_nearestDistance_summary.txt")
out_pdf   <- file.path(outdir, "MCF7_H3K27acGain_H3K27me3Loss_nearestDistance_plots.pdf")
out_png   <- file.path(outdir, "MCF7_H3K27acGain_H3K27me3Loss_nearestDistance_plots.png")

ac_to_me3 <- read_tsv(ac_to_me3_file, show_col_types = FALSE) %>%
  mutate(direction = "H3K27ac gain → nearest H3K27me3 loss")

me3_to_ac <- read_tsv(me3_to_ac_file, show_col_types = FALSE) %>%
  mutate(direction = "H3K27me3 loss → nearest H3K27ac gain")

dat <- bind_rows(ac_to_me3, me3_to_ac) %>%
  mutate(distance_bp = as.numeric(distance_bp))

stopifnot(all(is.finite(dat$distance_bp)))

summary_tbl <- dat %>%
  group_by(direction) %>%
  summarise(
    n = n(),
    median_bp = median(distance_bp, na.rm = TRUE),
    mean_bp   = mean(distance_bp, na.rm = TRUE),
    pct_overlap = 100 * mean(distance_bp == 0, na.rm = TRUE),
    pct_le_1kb  = 100 * mean(distance_bp <= 1000, na.rm = TRUE),
    pct_le_5kb  = 100 * mean(distance_bp <= 5000, na.rm = TRUE),
    pct_le_10kb = 100 * mean(distance_bp <= 10000, na.rm = TRUE),
    .groups = "drop"
  )

writeLines(capture.output(print(summary_tbl, n = Inf, width = Inf)), out_stats)

print(summary_tbl)

# ECDF
p_ecdf <- ggplot(dat, aes(x = distance_bp, color = direction)) +
  stat_ecdf(linewidth = 1.0) +
  scale_x_continuous(
    limits = c(0, quantile(dat$distance_bp, 0.99, na.rm = TRUE)),
    labels = comma
  ) +
  labs(
    title = "Distance to nearest reciprocal region",
    x = "Distance to nearest region (bp)",
    y = "ECDF",
    color = NULL
  ) +
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(size = 17, face = "bold"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, color = "black"),
    legend.position = "top",
    legend.text = element_text(size = 12)
  )

# Histogram, faceted
p_hist <- ggplot(dat, aes(x = distance_bp)) +
  geom_histogram(bins = 80, fill = "grey70", color = "white") +
  facet_wrap(~direction, ncol = 1, scales = "free_y") +
  scale_x_continuous(
    limits = c(0, quantile(dat$distance_bp, 0.99, na.rm = TRUE)),
    labels = comma
  ) +
  labs(
    title = "Nearest-distance distribution",
    x = "Distance to nearest region (bp)",
    y = "Count"
  ) +
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(size = 17, face = "bold"),
    strip.background = element_blank(),
    strip.text = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, color = "black")
  )

combined <- p_ecdf / p_hist + plot_layout(heights = c(1, 1.2))

ggsave(out_pdf, combined, width = 8.2, height = 9.5, device = cairo_pdf)
ggsave(out_png, combined, width = 8.2, height = 9.5, dpi = 600)

cat("Wrote:\n")
cat("  ", out_stats, "\n")
cat("  ", out_pdf, "\n")
cat("  ", out_png, "\n")
RSCRIPT

Rscript scripts/20_nearestDistance_H3K27acGain_vs_H3K27me3Loss.R
