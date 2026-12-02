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

# -----------------------------
# USER SETTINGS
# -----------------------------
OUTDIR="./deepTools_WTvsAA_AA1summits_refPoint_center"
PREFIX="WTvsAA_AA1q001_summits_center_2000bp_bin25"

MATRIX_GZ="${OUTDIR}/${PREFIX}.matrix.gz"
MATRIX_TAB="${OUTDIR}/${PREFIX}.matrix.tab"   # used to estimate ZMAX

UP=2000
DOWN=2000
BINSIZE=25

SAMPLE_LABELS=(WT1 WT2 WT3 AA1 AA2 AA3)

HEATMAP_PDF="${OUTDIR}/${PREFIX}.heatmap.OrRd.pdf"
HEATMAP_PNG="${OUTDIR}/${PREFIX}.heatmap.OrRd.png"

PROFILE_DATA="${OUTDIR}/${PREFIX}.profile.data.tsv"
PROFILE_TMP_PDF="${OUTDIR}/${PREFIX}.profile.deeptools_tmp.pdf"   # not final; keeps plotProfile happy

PROFILE_R_PDF="${OUTDIR}/${PREFIX}.profile.R.square.pdf"
PROFILE_R_PNG="${OUTDIR}/${PREFIX}.profile.R.square.png"

mkdir -p "${OUTDIR}"

# -----------------------------
# Conda init (batch-safe) + avoid set -u activation hook issues
# -----------------------------
if ! command -v conda >/dev/null 2>&1; then
  echo "ERROR: conda not found on PATH in batch job. Load your anaconda/miniconda module first." >&2
  exit 1
fi

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
set -u

# -----------------------------
# ZMAX from MATRIX_TAB (approx 99th percentile via reservoir sampling)
# -----------------------------
ZMAX_FILE="${OUTDIR}/${PREFIX}.zmax.txt"
ZMAX=""

if [[ -s "${ZMAX_FILE}" ]]; then
  ZMAX="$(cat "${ZMAX_FILE}")"
elif [[ -s "${MATRIX_TAB}" ]]; then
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
    cap = math.ceil(cap * 10.0) / 10.0
    if cap <= 0:
        cap = 5.0
print(f"{cap:.1f}")
PY
  ZMAX="$(cat "${ZMAX_FILE}")"
else
  ZMAX="20.0"
  echo "${ZMAX}" > "${ZMAX_FILE}"
fi

echo "Using zMax/yMax = ${ZMAX}"

# ==============================================================================
# PART A: deepTools (heatmap + export profile table)
# ==============================================================================
echo "[1/3] Activate deeptools_env ..."
set +u
conda activate deeptools_env
set -u

echo "plotHeatmap: $(plotHeatmap --version)"
echo "plotProfile: $(plotProfile --version)"

[[ -s "${MATRIX_GZ}" ]] || { echo "ERROR: missing matrix: ${MATRIX_GZ}" >&2; exit 1; }

echo "[2/3] plotHeatmap ..."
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

echo "[3/3] plotProfile -> export data table (for R) ..."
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
# PART B: R replot (square, grouped colors, no legend)
# ==============================================================================
echo "[4/4] Activate rplot_env and replot profile in R ..."

set +u
conda activate rplot_env
set -u

# Prevent your personal ~/R-*/library from being used (avoids ABI mismatch)
export R_LIBS_USER="$(mktemp -d)"

R_SCRIPT="${OUTDIR}/${PREFIX}.replot_profile.R"
cat > "${R_SCRIPT}" <<'RSCRIPT'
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

# -----------------------------
# Robust reader for deepTools outFileNameData
# - remove comment lines starting with '#'
# - keep tabs
# -----------------------------
raw <- readLines(profile_tsv, warn = FALSE)
raw <- raw[nzchar(raw)]
raw <- raw[!grepl("^\\s*#", raw)]
if (length(raw) < 2) stop("Profile data file has <2 non-comment lines: ", profile_tsv)

tmp <- tempfile(fileext = ".tsv")
writeLines(raw, tmp)

df <- read.delim(tmp, check.names = FALSE, stringsAsFactors = FALSE)
if (nrow(df) < 2) stop("Parsed profile table has <2 rows. Check: ", profile_tsv)

# Trim column names
names(df) <- trimws(names(df))

# -----------------------------
# Identify sample columns
# Prefer WT*/AA*; else fall back to all columns except first
# -----------------------------
all_cols <- names(df)
x_col <- all_cols[1]

sample_cols <- all_cols[grepl("^(WT|AA)", all_cols)]
if (length(sample_cols) == 0) {
  sample_cols <- all_cols[-1]
}

# Ensure sample cols exist and are numeric
if (length(sample_cols) == 0) stop("No sample columns detected in: ", profile_tsv)

for (c in sample_cols) {
  if (!c %in% names(df)) stop("Missing expected column: ", c)
  df[[c]] <- suppressWarnings(as.numeric(df[[c]]))
}

# -----------------------------
# Build x-axis (kb)
# deepTools may output:
#   - genomic positions (already in bp, often negative..positive)
#   - or bin index (0..N-1)
# We'll infer.
# -----------------------------
x_raw <- suppressWarnings(as.numeric(df[[x_col]]))
if (all(is.na(x_raw))) {
  # If the first column is not numeric, use row index
  x_raw <- seq_len(nrow(df)) - 1
}

# Heuristic: if it spans negative/positive and roughly matches window, treat as bp
use_as_bp <- any(x_raw < 0) && any(x_raw > 0) &&
             (max(abs(x_raw), na.rm = TRUE) >= 0.5 * max(up_bp, down_bp))

if (use_as_bp) {
  x_kb <- x_raw / 1000
} else {
  # treat as index and map to bin centers across [-up, +down]
  n_bins <- nrow(df)
  x_bp <- seq(-up_bp, down_bp - bin_bp, by = bin_bp) + (bin_bp / 2)
  if (length(x_bp) < n_bins) {
    # if deepTools wrote fewer points than expected, truncate to match n_bins
    x_bp <- seq(-up_bp, down_bp, length.out = n_bins)
  } else {
    x_bp <- x_bp[seq_len(n_bins)]
  }
  x_kb <- x_bp / 1000
}

# -----------------------------
# Make long table (base R; avoid tidyverse/rlang ABI issues)
# -----------------------------
COL_WT <- "#104E8B"  # dodgerblue4
COL_AA <- "#EE2C2C"  # red2

long_list <- vector("list", length(sample_cols))
for (i in seq_along(sample_cols)) {
  s <- sample_cols[i]
  y <- df[[s]]
  if (is.null(y)) stop("Column returned NULL: ", s)
  if (length(y) != length(x_kb)) stop("Length mismatch for ", s, ": y=", length(y), " x=", length(x_kb))
  grp <- if (grepl("^WT", s)) "WT" else if (grepl("^AA", s)) "AA" else "Other"
  col <- if (grp == "WT") COL_WT else if (grp == "AA") COL_AA else "grey50"
  long_list[[i]] <- data.frame(
    x_kb = x_kb,
    Sample = s,
    Signal = y,
    Group = grp,
    Color = col,
    stringsAsFactors = FALSE
  )
}
long <- do.call(rbind, long_list)
long$Sample <- factor(long$Sample, levels = sample_cols)

# -----------------------------
# Plot (square, no legend)
# -----------------------------
p <- ggplot(long, aes(x = x_kb, y = Signal, group = Sample, color = Color)) +
  geom_line(linewidth = 0.8) +
  geom_vline(xintercept = 0, linewidth = 0.35) +
  scale_color_identity() +
  coord_cartesian(ylim = c(0, zmax), expand = FALSE) +
  labs(x = NULL, y = "H3K27ac signal") +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 12, color = "black"),
    plot.margin = margin(6, 6, 6, 6)
  )

# Export square
w <- 4.2; h <- 4.2

if (capabilities("cairo")) {
  grDevices::cairo_pdf(out_pdf, width = w, height = h)
  print(p); dev.off()
  grDevices::png(out_png, width = w, height = h, units = "in", res = 600, type = "cairo")
  print(p); dev.off()
} else {
  grDevices::pdf(out_pdf, width = w, height = h, useDingbats = FALSE)
  print(p); dev.off()
  grDevices::png(out_png, width = w, height = h, units = "in", res = 600)
  print(p); dev.off()
}
RSCRIPT

