#!/bin/bash
#SBATCH --job-name=dt_WTAA_heatmap_Rprofile
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=dt_WTAA_heatmap_Rprofile.%j.out
#SBATCH --error=dt_WTAA_heatmap_Rprofile.%j.err

set -euo pipefail

# ==============================================================================
# PURPOSE
#   1) plotHeatmap (deepTools) from an existing computeMatrix output
#   2) plotProfile (deepTools) -> export numeric data table
#   3) Re-plot profile in R (publication control):
#        - square panel
#        - WT1-3 same color (dodgerblue4)
#        - AA1-3 same color (red2)
#        - NO legend (including no "genes" legend/title)
#
# REQUIREMENTS
#   - deepTools available in conda env: deeptools_env
#   - Rscript available on compute node (module load R if needed)
# ==============================================================================

# -----------------------------
# USER SETTINGS (edit if needed)
# -----------------------------
OUTDIR="./deepTools_WTvsAA_AA1summits_refPoint_center"
PREFIX="WTvsAA_AA1q001_summits_center_2000bp_bin25"

# Matrix from computeMatrix (already generated)
MATRIX_GZ="${OUTDIR}/${PREFIX}.matrix.gz"
MATRIX_TAB="${OUTDIR}/${PREFIX}.matrix.tab"   # optional but recommended for ZMAX estimation

# Window used when computeMatrix was made (must match your matrix)
UP=2000
DOWN=2000
BINSIZE=25

# Labels (must match sample order used in computeMatrix)
SAMPLE_LABELS=(WT1 WT2 WT3 AA1 AA2 AA3)

# Output files
HEATMAP_PDF="${OUTDIR}/${PREFIX}.heatmap.OrRd.pdf"
HEATMAP_PNG="${OUTDIR}/${PREFIX}.heatmap.OrRd.png"

PROFILE_DATA="${OUTDIR}/${PREFIX}.profile.data.tsv"          # exported by deepTools
PROFILE_R_PDF="${OUTDIR}/${PREFIX}.profile.R.square.pdf"     # final (R) profile
PROFILE_R_PNG="${OUTDIR}/${PREFIX}.profile.R.square.png"     # final (R) profile

# Temporary (optional) deepTools profile plot (not used for final figure)
PROFILE_TMP_PDF="${OUTDIR}/${PREFIX}.profile.deeptools_tmp.pdf"

mkdir -p "${OUTDIR}"


# --- conda activation can break under "set -u"; disable nounset just for activation
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
export ADDR2LINE="$(command -v addr2line 2>/dev/null || true)"
conda activate deeptools_env
set -u


# -----------------------------
# Activate deepTools environment (batch-safe)
# -----------------------------
# -----------------------------
# Activate deepTools environment (batch-safe)
#   NOTE: conda activation hooks can trip "set -u" (nounset), so we
#         disable nounset only during activation.
# -----------------------------
if command -v conda >/dev/null 2>&1; then
  set +u
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate deeptools_env
  set -u
else
  echo "ERROR: conda not found on PATH in batch job. Load anaconda/miniconda module first." >&2
  exit 1
fi



# -----------------------------
# Ensure R is available
# -----------------------------
if ! command -v Rscript >/dev/null 2>&1; then
  # Try common module name; adjust if your cluster uses something else
  module load R >/dev/null 2>&1 || true
fi
command -v Rscript >/dev/null 2>&1 || { echo "ERROR: Rscript not found. Load an R module or use an env with R." >&2; exit 1; }

# -----------------------------
# Sanity checks
# -----------------------------
[[ -s "${MATRIX_GZ}" ]] || { echo "ERROR: missing matrix: ${MATRIX_GZ}" >&2; exit 1; }

# -----------------------------
# ZMAX handling
#   - reuse saved zmax if exists
#   - else estimate from MATRIX_TAB (reservoir sampling ~99th percentile)
#   - else fallback
# -----------------------------
ZMAX=""
ZMAX_FILE="${OUTDIR}/${PREFIX}.zmax.txt"

if [[ -s "${ZMAX_FILE}" ]]; then
  ZMAX="$(cat "${ZMAX_FILE}")"
fi

if [[ -z "${ZMAX}" && -s "${MATRIX_TAB}" ]]; then
  python - "${MATRIX_TAB}" > "${ZMAX_FILE}" <<'PY'
import sys, math, random
tab = sys.argv[1]
target_q = 0.99
k = 2000000  # reservoir size
reservoir = []
n = 0
with open(tab, "r") as f:
    for line in f:
        if not line.strip(): 
            continue
        if line.startswith("@") or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        for x in parts[6:]:
            try:
                v = float(x)
            except:
                continue
            if not math.isfinite(v):
                continue
            n += 1
            if len(reservoir) < k:
                reservoir.append(v)
            else:
                j = random.randrange(n)
                if j < k:
                    reservoir[j] = v

if not reservoir:
    cap = 5.0
else:
    reservoir.sort()
    idx = int(math.ceil(target_q * (len(reservoir) - 1)))
    cap = reservoir[idx]
    cap = math.ceil(cap * 10.0) / 10.0  # round up to 0.1
    if cap <= 0:
        cap = 5.0
print(f"{cap:.1f}")
PY
  ZMAX="$(cat "${ZMAX_FILE}")"
fi

if [[ -z "${ZMAX}" ]]; then
  ZMAX="20.0"
  echo "${ZMAX}" > "${ZMAX_FILE}"
fi

echo "Using zMax/yMax = ${ZMAX}"

# ==============================================================================
# (1) plotHeatmap (deepTools)
# ==============================================================================
echo "[1/3] plotHeatmap ..."
plotHeatmap \
  -m "${MATRIX_GZ}" \
  --samplesLabel "${SAMPLE_LABELS[@]}" \
  --regionsLabel "AA1_summits_q0.01" \
  --whatToShow 'heatmap and colorbar' \
  --colorMap OrRd \
  --zMin 0 --zMax "${ZMAX}" \
  --heatmapHeight 7.0 \
  --heatmapWidth 3.6 \
  --legendLocation upper-right \
  --plotTitle "" \
  --refPointLabel "Summit" \
  --startLabel "-2 kb" \
  --endLabel "+2 kb" \
  --labelRotation 0 \
  --boxAroundHeatmaps yes \
  -out "${HEATMAP_PDF}"

plotHeatmap \
  -m "${MATRIX_GZ}" \
  --samplesLabel "${SAMPLE_LABELS[@]}" \
  --regionsLabel "AA1_summits_q0.01" \
  --whatToShow 'heatmap and colorbar' \
  --colorMap OrRd \
  --zMin 0 --zMax "${ZMAX}" \
  --heatmapHeight 7.0 \
  --heatmapWidth 3.6 \
  --legendLocation upper-right \
  --plotTitle "" \
  --refPointLabel "Summit" \
  --startLabel "-2 kb" \
  --endLabel "+2 kb" \
  --labelRotation 0 \
  --boxAroundHeatmaps yes \
  --dpi 600 \
  -out "${HEATMAP_PNG}"

# ==============================================================================
# (2) plotProfile (deepTools) -> DATA ONLY (for R)
# ==============================================================================
echo "[2/3] plotProfile -> export data table ..."
plotProfile \
  -m "${MATRIX_GZ}" \
  --samplesLabel "${SAMPLE_LABELS[@]}" \
  --plotType lines \
  --averageType mean \
  --yMin 0 --yMax "${ZMAX}" \
  --plotHeight 4.2 \
  --plotWidth  4.2 \
  --legendLocation upper-right \
  --plotTitle "" \
  --refPointLabel "Summit" \
  --startLabel "-2 kb" \
  --endLabel "+2 kb" \
  --yAxisLabel "H3K27ac signal" \
  --outFileNameData "${PROFILE_DATA}" \
  -out "${PROFILE_TMP_PDF}"

# ==============================================================================
# (3) Re-plot profile in R (square, grouped colors, no legend)
# ==============================================================================
echo "[3/3] Replot profile in R (square; WT=dodgerblue4; AA=red2; no legend) ..."

R_SCRIPT="${OUTDIR}/${PREFIX}.replot_profile.R"
cat > "${R_SCRIPT}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(tidyverse)
})

args <- commandArgs(trailingOnly = TRUE)
profile_tsv <- args[1]
out_pdf     <- args[2]
out_png     <- args[3]
zmax        <- as.numeric(args[4])
up_bp       <- as.numeric(args[5])
down_bp     <- as.numeric(args[6])
bin_bp      <- as.numeric(args[7])

# Colors (match your scheme)
COL_WT <- "#104E8B"  # dodgerblue4
COL_AA <- "#EE2C2C"  # red2

df <- read.delim(profile_tsv, check.names = FALSE)

# deepTools plotProfile data typically has first column as bin index (or similar)
# and remaining columns as samples. We treat the first column as row index.
sample_cols <- colnames(df)[-1]

# Build x (kb) from known window/bin settings; use bin centers.
n_bins <- nrow(df)
expected_bins <- (up_bp + down_bp) / bin_bp
if (abs(n_bins - expected_bins) > 2) {
  warning(sprintf("n_bins=%d but expected~%d from (UP+DOWN)/bin. Continuing anyway.", n_bins, expected_bins))
}
x_bp <- seq(-up_bp, down_bp - bin_bp, by = bin_bp) + (bin_bp / 2)
x_bp <- x_bp[seq_len(min(length(x_bp), n_bins))]
df <- df[seq_len(length(x_bp)), , drop=FALSE]
df$x_kb <- x_bp / 1000

long <- df %>%
  select(x_kb, all_of(sample_cols)) %>%
  pivot_longer(-x_kb, names_to = "Sample", values_to = "Signal") %>%
  mutate(
    Group = case_when(
      grepl("^WT", Sample) ~ "WT",
      grepl("^AA", Sample) ~ "AA",
      TRUE ~ "Other"
    ),
    Color = case_when(
      Group == "WT" ~ COL_WT,
      Group == "AA" ~ COL_AA,
      TRUE ~ "grey50"
    )
  )

# Order lines to keep deterministic overlay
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
  labs(
    x = NULL,
    y = "H3K27ac signal"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 12, color = "black"),
    plot.margin = margin(6, 6, 6, 6)
  )

ggsave(out_pdf, p, width = 4.2, height = 4.2, units = "in", device = cairo_pdf)
ggsave(out_png, p, width = 4.2, height = 4.2, units = "in", dpi = 600)
RSCRIPT

Rscript "${R_SCRIPT}" "${PROFILE_DATA}" "${PROFILE_R_PDF}" "${PROFILE_R_PNG}" "${ZMAX}" "${UP}" "${DOWN}" "${BINSIZE}"

echo "DONE"
echo "  Heatmap: ${HEATMAP_PDF} ; ${HEATMAP_PNG}"
echo "  Profile (R): ${PROFILE_R_PDF} ; ${PROFILE_R_PNG}"
echo "  Profile data: ${PROFILE_DATA}"

