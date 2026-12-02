#!/bin/bash
#SBATCH -J MB468_H3K27ac_unionCM
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=24G
#SBATCH -t 06:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -euo pipefail

mkdir -p logs
cd /home/cc452/sicinskilab/cc452/MB468_H3K27ac

OUTDIR="13_unionPeaks_matrix"
mkdir -p "${OUTDIR}"

REGIONS="downstream/union_peaks.bed"

BW=(
  "03_bigwig/MB468_Veh_1.CPM.bw"
  "03_bigwig/MB468_Veh_2.CPM.bw"
  "03_bigwig/MB468_Tegto_1.CPM.bw"
  "03_bigwig/MB468_Tegto_2.CPM.bw"
)

for f in "${REGIONS}" "${BW[@]}"; do
  [[ -s "${f}" ]] || { echo "[ERROR] Missing file: ${f}" >&2; exit 1; }
done

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

computeMatrix reference-point \
  --referencePoint center \
  -R "${REGIONS}" \
  -S "${BW[@]}" \
  -a 3000 \
  -b 3000 \
  --binSize 50 \
  --missingDataAsZero \
  --sortRegions no \
  --numberOfProcessors 2 \
  --samplesLabel MB468_Veh_1 MB468_Veh_2 MB468_Tegto_1 MB468_Tegto_2 \
  -o "${OUTDIR}/MB468_H3K27ac_unionPeaks.matrix.gz" \
  --outFileNameMatrix "${OUTDIR}/MB468_H3K27ac_unionPeaks.matrix.tab" \
  --outFileSortedRegions "${OUTDIR}/MB468_H3K27ac_unionPeaks.sortedRegions.bed"

echo "[OK] Wrote:"
echo "  ${OUTDIR}/MB468_H3K27ac_unionPeaks.matrix.gz"
echo "  ${OUTDIR}/MB468_H3K27ac_unionPeaks.matrix.tab"
echo "  ${OUTDIR}/MB468_H3K27ac_unionPeaks.sortedRegions.bed"
