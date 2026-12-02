#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=24G
#SBATCH -t 04:00:00
#SBATCH -J MCF7_H3K27me3_unionCenter
#SBATCH -o logs/MCF7_H3K27me3_unionCenter.%j.out
#SBATCH -e logs/MCF7_H3K27me3_unionCenter.%j.err

set -euo pipefail

cd /home/cc452/sicinskilab/cc452/MCF7_H3K27me3

# --------------------------------------------------
# Activate deepTools env
# --------------------------------------------------
set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env
set -u

# --------------------------------------------------
# Inputs
# --------------------------------------------------
REGIONS_BED="downstream/union_peaks.bed"

BW1="bigwig_CPM/MCF7_Veh_H3K27me3_1_aln.CPM.bw"
BW2="bigwig_CPM/MCF7_Veh_H3K27me3_2_aln.CPM.bw"
BW3="bigwig_CPM/MCF7_Tegto_H3K27me3_1_aln.CPM.bw"
BW4="bigwig_CPM/MCF7_Tegto_H3K27me3_2_aln.CPM.bw"

OUTDIR="downstream/deeptools_all_union_centers"
mkdir -p "${OUTDIR}"

MATRIX_GZ="${OUTDIR}/matrix_allUnion_center_6kb.gz"
MATRIX_TAB="${OUTDIR}/matrix_allUnion_center_6kb.tab"
PROFILE_PNG="${OUTDIR}/MCF7_H3K27me3_allUnion_center_profile.png"
HEATMAP_PNG="${OUTDIR}/MCF7_H3K27me3_allUnion_center_heatmap.png"

# --------------------------------------------------
# Parameters
# --------------------------------------------------
UP=3000
DOWN=3000
BIN=25

# --------------------------------------------------
# Checks
# --------------------------------------------------
echo "Using regions: ${REGIONS_BED}"
printf 'Using bigWigs:\n  %s\n  %s\n  %s\n  %s\n' "${BW1}" "${BW2}" "${BW3}" "${BW4}"

test -s "${REGIONS_BED}"
test -s "${BW1}"
test -s "${BW2}"
test -s "${BW3}"
test -s "${BW4}"

echo
wc -l "${REGIONS_BED}"
echo

# --------------------------------------------------
# computeMatrix
# --------------------------------------------------
computeMatrix reference-point \
  --referencePoint center \
  -R "${REGIONS_BED}" \
  -S "${BW1}" "${BW2}" "${BW3}" "${BW4}" \
  --samplesLabel Veh_1 Veh_2 Tegto_1 Tegto_2 \
  -b "${UP}" \
  -a "${DOWN}" \
  --binSize "${BIN}" \
  --skipZeros \
  --missingDataAsZero \
  --smartLabels \
  --numberOfProcessors 4 \
  --outFileName "${MATRIX_GZ}" \
  --outFileNameMatrix "${MATRIX_TAB}"

echo "Wrote matrix:"
echo "  ${MATRIX_GZ}"
echo "  ${MATRIX_TAB}"

# --------------------------------------------------
# Quick check plots
# --------------------------------------------------
plotProfile \
  -m "${MATRIX_GZ}" \
  --perGroup \
  --plotType lines \
  --colors dodgerblue dodgerblue red red \
  --legendLocation upper-right \
  --refPointLabel "Center" \
  --samplesLabel Veh_1 Veh_2 Tegto_1 Tegto_2 \
  --yAxisLabel "H3K27me3 signal (CPM)" \
  --plotFile "${PROFILE_PNG}"

plotHeatmap \
  -m "${MATRIX_GZ}" \
  --colorMap OrRd \
  --whatToShow 'heatmap and colorbar' \
  --refPointLabel "Center" \
  --samplesLabel Veh_1 Veh_2 Tegto_1 Tegto_2 \
  --zMin 0 \
  --missingDataColor white \
  --plotFile "${HEATMAP_PNG}"

echo "Wrote quick check plots:"
echo "  ${PROFILE_PNG}"
echo "  ${HEATMAP_PNG}"
echo "Done."
