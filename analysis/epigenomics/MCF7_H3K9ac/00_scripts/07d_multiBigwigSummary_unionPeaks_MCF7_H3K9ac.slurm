#!/bin/bash
#SBATCH -J MCF7_H3K9ac_mbw
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=8000
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
DEEPTOOLS_BIN="/home/cc452/.conda/envs/deeptools_env/bin/multiBigwigSummary"

mkdir -p logs 09_scatter_inputs

PEAK_BED="06_union_counts/union_peaks.bed"
CHROMSIZES="00_scripts/hg38.chrom.sizes"

BW_Veh1="03_bigwig/MCF7_Veh_1_H3K9ac.CPM.bw"
BW_Veh2="03_bigwig/MCF7_Veh_2_H3K9ac.CPM.bw"
BW_Teg1="03_bigwig/MCF7_Tegto_1_H3K9ac.CPM.bw"
BW_Teg2="03_bigwig/MCF7_Tegto_2_H3K9ac.CPM.bw"

FLANK=250
OUTP="09_scatter_inputs/chipSignals_MCF7_H3K9ac_unionPeaks_500bp"

# bedtools for clipping
set +u
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate /home/cc452/.conda/envs/bedtools_env
set -u 2>/dev/null || true

command -v bedtools >/dev/null 2>&1 || { echo "[ERROR] bedtools not found"; exit 1; }
[[ -x "${DEEPTOOLS_BIN}" ]] || { echo "[ERROR] missing ${DEEPTOOLS_BIN}"; exit 1; }

for f in "${PEAK_BED}" "${BW_Veh1}" "${BW_Veh2}" "${BW_Teg1}" "${BW_Teg2}" "${CHROMSIZES}"; do
  [[ -f "${f}" ]] || { echo "[ERROR] Missing: ${f}" >&2; exit 1; }
done

TMP1="$(mktemp)"
TMP2="$(mktemp)"

# midpoint as 1bp, sorted
awk -v OFS="\t" '
  $1 ~ /^chr/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {
    mid = int(($2 + $3)/2);
    if (mid < 0) mid = 0;
    print $1, mid, mid+1
  }' "${PEAK_BED}" \
| LC_ALL=C sort -k1,1 -k2,2n > "${TMP1}"

# slop to 500bp windows, clipped to chrom sizes
bedtools slop -i "${TMP1}" -g "${CHROMSIZES}" -b "${FLANK}" \
| LC_ALL=C sort -k1,1 -k2,2n > "${TMP2}"

echo "[INFO] n_windows = $(wc -l < "${TMP2}")"

"${DEEPTOOLS_BIN}" BED-file \
  --bwfiles "${BW_Veh1}" "${BW_Veh2}" "${BW_Teg1}" "${BW_Teg2}" \
  --BED "${TMP2}" \
  --labels MCF7_Veh_1 MCF7_Veh_2 MCF7_Tegto_1 MCF7_Tegto_2 \
  --outFileName "${OUTP}.npz" \
  --outRawCounts "${OUTP}.tab"

rm -f "${TMP1}" "${TMP2}"

echo "[OK] Wrote:"
echo "  ${OUTP}.tab"
echo "  ${OUTP}.npz"
