#!/bin/bash
#SBATCH -J DU145_H3K27ac_mbw
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=8000
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail
# NOTE: do NOT set -u globally; conda activation scripts may reference unset vars.

# ============================================================
# DU145 H3K27ac: multiBigwigSummary rawCounts table for scatter
# - Input bigWigs: CPM normalized
# - Regions: union_peaks.bed, converted to fixed 500 bp windows at midpoint
# - Output: .tab (for desktop R scatter) + .npz
# ============================================================

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
DEEPTOOLS_ENV="/home/cc452/.conda/envs/deeptools_env"

WORKDIR="/home/cc452/sicinskilab/cc452/DU145_H3K27ac"
cd "${WORKDIR}"

mkdir -p logs 09_scatter_inputs

PEAK_BED="downstream/union_peaks.bed"

BW_Veh1="03_bigwig/DU145_Veh_1.CPM.bw"
BW_Veh2="03_bigwig/DU145_Veh_2.CPM.bw"
BW_Veh3="03_bigwig/DU145_Veh_3.CPM.bw"
BW_Teg1="03_bigwig/DU145_Tegto_1.CPM.bw"
BW_Teg2="03_bigwig/DU145_Tegto_2.CPM.bw"
BW_Teg3="03_bigwig/DU145_Tegto_3.CPM.bw"

FLANK=250
OUTP="09_scatter_inputs/chipSignals_DU145_H3K27ac_unionPeaks_500bp"

# -----------------------------
# Activate deepTools (protect against nounset issues)
# -----------------------------
# Some conda activation hooks reference variables that may be unset.
# If your environment has binutils hooks, this avoids "ADDR2LINE: unbound variable".
set +u
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate "${DEEPTOOLS_ENV}"
set -u 2>/dev/null || true   # optional: re-enable nounset after activation (safe)

echo "[INFO] multiBigwigSummary: $(command -v multiBigwigSummary)"
multiBigwigSummary --version || true

# -----------------------------
# Check inputs
# -----------------------------
for f in "${PEAK_BED}" "${BW_Veh1}" "${BW_Veh2}" "${BW_Veh3}" "${BW_Teg1}" "${BW_Teg2}" "${BW_Teg3}"; do
  if [[ ! -f "${f}" ]]; then
    echo "[ERROR] Missing: ${f}" >&2
    exit 1
  fi
done

# -----------------------------
# Build midpoint-centered 500bp windows BED
# -----------------------------
TMPBED="$(mktemp)"
awk -v OFS="\t" -v F="${FLANK}" '
  $1 ~ /^chr/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {
    mid = int(($2 + $3)/2);
    s = mid - F; if (s < 0) s = 0;
    e = mid + F;
    print $1, s, e
  }' "${PEAK_BED}" \
| LC_ALL=C sort -k1,1 -k2,2n > "${TMPBED}"

echo "[INFO] n_windows = $(wc -l < "${TMPBED}")"

# -----------------------------
# Run multiBigwigSummary + rawCounts
# -----------------------------
multiBigwigSummary BED-file \
  --bwfiles "${BW_Veh1}" "${BW_Veh2}" "${BW_Veh3}" "${BW_Teg1}" "${BW_Teg2}" "${BW_Teg3}" \
  --BED "${TMPBED}" \
  --labels DU145_Veh_1 DU145_Veh_2 DU145_Veh_3 DU145_Tegto_1 DU145_Tegto_2 DU145_Tegto_3 \
  --outFileName "${OUTP}.npz" \
  --outRawCounts "${OUTP}.tab"

rm -f "${TMPBED}"

echo "[OK] Wrote:"
echo "  ${OUTP}.tab"
echo "  ${OUTP}.npz"
