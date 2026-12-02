#!/bin/bash
#SBATCH -J MB468_H3K27ac_mbw
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=8000
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail
# Do NOT enable nounset (-u) in these pipelines; conda + heredocs + awk can trip it.

# ============================================================
# MB468 H3K27ac: multiBigwigSummary rawCounts table for scatter
# - Input bigWigs: CPM normalized (*.CPM.bw)
# - Regions: UNION peaks from MACS2 narrowPeak (all 4), merged
# - Windows: midpoint-centered 500 bp windows (±250 bp), CLIPPED to chrom sizes
# - Output: .tab (for desktop R scatter) + .npz
# ============================================================

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
DEEPTOOLS_ENV="/home/cc452/.conda/envs/deeptools_env"
BEDTOOLS_ENV="/home/cc452/.conda/envs/bedtools_env"

WORKDIR="/home/cc452/sicinskilab/cc452/MB468_H3K27ac"
cd "${WORKDIR}"

mkdir -p logs 09_scatter_inputs downstream

# -----------------------------
# Inputs
# -----------------------------
PEAKDIR="04_peaks_macs2"

P1="${PEAKDIR}/MB468_Veh_1_peaks.narrowPeak"
P2="${PEAKDIR}/MB468_Veh_2_peaks.narrowPeak"
P3="${PEAKDIR}/MB468_Tegto_1_peaks.narrowPeak"
P4="${PEAKDIR}/MB468_Tegto_2_peaks.narrowPeak"

BW_Veh1="03_bigwig/MB468_Veh_1.CPM.bw"
BW_Veh2="03_bigwig/MB468_Veh_2.CPM.bw"
BW_Teg1="03_bigwig/MB468_Tegto_1.CPM.bw"
BW_Teg2="03_bigwig/MB468_Tegto_2.CPM.bw"

# Union peaks output (BED3)
UNION_BED="downstream/union_peaks.bed"

# 500bp windowing
FLANK=250
OUTP="09_scatter_inputs/chipSignals_MB468_H3K27ac_unionPeaks_500bp_CPM"

# -----------------------------
# Activate bedtools to build union peaks
# -----------------------------
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate "${BEDTOOLS_ENV}"

echo "[INFO] bedtools: $(command -v bedtools)"

# -----------------------------
# Check peak inputs
# -----------------------------
for f in "${P1}" "${P2}" "${P3}" "${P4}"; do
  [[ -s "${f}" ]] || { echo "[ERROR] Missing peak file: ${f}" >&2; exit 1; }
done

# -----------------------------
# Build UNION peaks (BED3 merged)
# -----------------------------
echo "[INFO] Building union peaks: ${UNION_BED}"
cat "${P1}" "${P2}" "${P3}" "${P4}" \
  | awk 'BEGIN{OFS="\t"} NF>=3 {print $1,$2,$3}' \
  | awk '$1 ~ /^chr/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {print}' \
  | LC_ALL=C sort -k1,1 -k2,2n \
  | bedtools merge -i - \
  > "${UNION_BED}"

echo "[INFO] n_union_peaks = $(wc -l < "${UNION_BED}")"

# -----------------------------
# Activate deepTools for multiBigwigSummary
# -----------------------------
conda activate "${DEEPTOOLS_ENV}"

echo "[INFO] multiBigwigSummary: $(command -v multiBigwigSummary)"
multiBigwigSummary --version || true

# -----------------------------
# Check bigWigs
# -----------------------------
for f in "${UNION_BED}" "${BW_Veh1}" "${BW_Veh2}" "${BW_Teg1}" "${BW_Teg2}"; do
  [[ -s "${f}" ]] || { echo "[ERROR] Missing: ${f}" >&2; exit 1; }
done

# -----------------------------
# Build chrom.sizes from a bigWig so we can CLIP intervals
# (prevents pyBigWig "Invalid interval bounds!")
# -----------------------------
CHROMSIZES="$(mktemp)"
python - "${BW_Veh1}" > "${CHROMSIZES}" <<'PY'
import sys, pyBigWig
bw_path = sys.argv[1]
bw = pyBigWig.open(bw_path)
for c, L in bw.chroms().items():
    print(f"{c}\t{L}")
bw.close()
PY

echo "[INFO] chrom.sizes lines = $(wc -l < "${CHROMSIZES}")"

# -----------------------------
# Build midpoint-centered 500bp windows BED, CLIPPED to chrom sizes
# -----------------------------
TMPBED="$(mktemp)"
awk -v OFS="\t" -v F="${FLANK}" '
  NR==FNR { sz[$1]=$2; next }   # first file = chrom sizes
  $1 ~ /^chr/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {
    chr=$1
    if (!(chr in sz)) next
    mid = int(($2 + $3)/2)
    s = mid - F
    e = mid + F
    if (s < 0) s = 0
    if (e > sz[chr]) e = sz[chr]
    if (e > s) print chr, s, e
  }' "${CHROMSIZES}" "${UNION_BED}" \
| LC_ALL=C sort -k1,1 -k2,2n > "${TMPBED}"

echo "[INFO] n_windows_500bp (clipped) = $(wc -l < "${TMPBED}")"
echo "[INFO] bad intervals (end<=start) should be 0: $(awk '$3<=$2{c++} END{print c+0}' "${TMPBED}")"

# -----------------------------
# Run multiBigwigSummary + rawCounts
# -----------------------------
multiBigwigSummary BED-file \
  --bwfiles "${BW_Veh1}" "${BW_Veh2}" "${BW_Teg1}" "${BW_Teg2}" \
  --BED "${TMPBED}" \
  --labels MB468_Veh_1 MB468_Veh_2 MB468_Tegto_1 MB468_Tegto_2 \
  --outFileName "${OUTP}.npz" \
  --outRawCounts "${OUTP}.tab"

rm -f "${TMPBED}" "${CHROMSIZES}"

echo "[OK] Wrote:"
echo "  ${UNION_BED}"
echo "  ${OUTP}.tab"
echo "  ${OUTP}.npz"
