#!/bin/bash
#SBATCH --job-name=dt_WTvsAA_summits
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=dt_WTvsAA_summits.%j.out
#SBATCH --error=dt_WTvsAA_summits.%j.err

set -euo pipefail

# -----------------------------
# Inputs
# -----------------------------
BED="AA1_q0.01_summits.bed"

BWS=(
  WT1_aln.bam.bw
  WT2_aln.bam.bw
  WT3_aln.bam.bw
  AA1_aln.bam.bw
  AA2_aln.bam.bw
  AA3_aln.bam.bw
)

SAMPLE_LABELS=(WT1 WT2 WT3 AA1 AA2 AA3)

# -----------------------------
# Parameters
# -----------------------------
UP=2000
DOWN=2000
BINSIZE=25
SORT_SAMPLES=1   # deterministic ordering: sort by WT1 mean signal

# -----------------------------
# Output
# -----------------------------
OUTDIR="./deepTools_WTvsAA_AA1summits_refPoint_center"
PREFIX="WTvsAA_AA1q001_summits_center_${UP}bp_bin${BINSIZE}"
mkdir -p "${OUTDIR}"

MATRIX_GZ="${OUTDIR}/${PREFIX}.matrix.gz"
MATRIX_TAB="${OUTDIR}/${PREFIX}.matrix.tab"
REGIONS_SORTED="${OUTDIR}/${PREFIX}.regions.sorted.bed"

HEATMAP_PDF="${OUTDIR}/${PREFIX}.heatmap.pdf"
HEATMAP_PNG="${OUTDIR}/${PREFIX}.heatmap.png"
PROFILE_PDF="${OUTDIR}/${PREFIX}.profile.pdf"
PROFILE_PNG="${OUTDIR}/${PREFIX}.profile.png"

# -----------------------------
# Optional: ensure conda works in batch
# (If your batch shell already has deeptools_env, this is harmless.)
# -----------------------------
if command -v conda >/dev/null 2>&1; then
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate deeptools_env
fi

# -----------------------------
# Sanity checks
# -----------------------------
for f in "${BED}" "${BWS[@]}"; do
  [[ -s "$f" ]] || { echo "ERROR: missing or empty file: $f" >&2; exit 1; }
done

echo "computeMatrix: $(computeMatrix --version)"
echo "plotHeatmap:  $(plotHeatmap --version)"
echo "plotProfile:  $(plotProfile --version)"

# -----------------------------
# 1) computeMatrix
# -----------------------------
echo "[1/4] computeMatrix reference-point center ..."
computeMatrix reference-point \
  --referencePoint center \
  -b ${UP} -a ${DOWN} \
  -R "${BED}" \
  -S "${BWS[@]}" \
  --binSize ${BINSIZE} \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  --sortUsingSamples ${SORT_SAMPLES} \
  --outFileSortedRegions "${REGIONS_SORTED}" \
  --outFileNameMatrix "${MATRIX_TAB}" \
  --numberOfProcessors ${SLURM_CPUS_PER_TASK} \
  -o "${MATRIX_GZ}"

# -----------------------------
# 2) Robust cap (approx 99th percentile) via reservoir sampling
#    This avoids loading tens of millions of values into RAM.
# -----------------------------
echo "[2/4] Compute 99th percentile cap (zMax/yMax) ..."
ZMAX_FILE="${OUTDIR}/${PREFIX}.zmax.txt"

python - "${MATRIX_TAB}" > "${ZMAX_FILE}" <<'PY'
import sys, math, random

tab = sys.argv[1]
target_q = 0.99
k = 2000000  # reservoir size (2M). Increase if you have very large matrices & want tighter estimate.

reservoir = []
n = 0

with open(tab, "r") as f:
    for line in f:
        if not line.strip():
            continue
        if line.startswith("@") or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        # first 6 columns: region meta; remaining: signal bins across samples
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
    # round up to a clean 0.1
    cap = math.ceil(cap * 10.0) / 10.0
    if cap <= 0:
        cap = 5.0

print(f"{cap:.1f}")
PY

ZMAX="$(cat "${ZMAX_FILE}")"
echo "  Using zMax/yMax = ${ZMAX}"

# -----------------------------
# 3) plotHeatmap (PDF + 600 dpi PNG)
# -----------------------------
echo "[3/4] plotHeatmap ..."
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
  --dpi 600 \
  -out "${HEATMAP_PNG}"

# -----------------------------
# 4) plotProfile (PDF + 600 dpi PNG)
# -----------------------------
echo "[4/4] plotProfile ..."
plotProfile \
  -m "${MATRIX_GZ}" \
  --samplesLabel "${SAMPLE_LABELS[@]}" \
  --plotType lines \
  --averageType mean \
  --yMin 0 --yMax "${ZMAX}" \
  --plotHeight 10.0 \
  --plotWidth 4.2 \
  --legendLocation upper-right \
  --plotTitle "" \
  -out "${PROFILE_PDF}"

plotProfile \
  -m "${MATRIX_GZ}" \
  --samplesLabel "${SAMPLE_LABELS[@]}" \
  --plotType lines \
  --averageType mean \
  --yMin 0 --yMax "${ZMAX}" \
  --plotHeight 10.0 \
  --plotWidth 4.2 \
  --legendLocation upper-right \
  --plotTitle "" \
  --dpi 600 \
  -out "${PROFILE_PNG}"

echo "DONE"
echo "  Heatmap:  ${HEATMAP_PDF} ; ${HEATMAP_PNG}"
echo "  Profile:  ${PROFILE_PDF} ; ${PROFILE_PNG}"

