#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=28G
#SBATCH -t 04:00:00
#SBATCH -J MCF7_commonK27_mtx
#SBATCH -o logs/MCF7_commonK27_mtx.%j.out
#SBATCH -e logs/MCF7_commonK27_mtx.%j.err

set -euo pipefail

ME3_DIR="/home/cc452/sicinskilab/cc452/MCF7_H3K27me3"
AC_DIR="/home/cc452/sicinskilab/cc452/MCF7_H3K27ac"

cd "${ME3_DIR}"

# --------------------------------------------------
# Activate deepTools
# --------------------------------------------------
set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env
set -u

# --------------------------------------------------
# Inputs
# --------------------------------------------------
REGIONS_BED="${ME3_DIR}/downstream/H3K27ac_H3K27me3_common/MCF7_H3K27ac_H3K27me3_common_regions.bed"

AC_BW1="${AC_DIR}/03_bigwig/MCF7_Veh_1.CPM.bw"
AC_BW2="${AC_DIR}/03_bigwig/MCF7_Veh_2.CPM.bw"
AC_BW3="${AC_DIR}/03_bigwig/MCF7_Veh_3.CPM.bw"
AC_BW4="${AC_DIR}/03_bigwig/MCF7_Tegto_1.CPM.bw"
AC_BW5="${AC_DIR}/03_bigwig/MCF7_Tegto_2.CPM.bw"
AC_BW6="${AC_DIR}/03_bigwig/MCF7_Tegto_3.CPM.bw"

ME3_BW1="${ME3_DIR}/bigwig_CPM/MCF7_Veh_H3K27me3_1_aln.CPM.bw"
ME3_BW2="${ME3_DIR}/bigwig_CPM/MCF7_Veh_H3K27me3_2_aln.CPM.bw"
ME3_BW3="${ME3_DIR}/bigwig_CPM/MCF7_Tegto_H3K27me3_1_aln.CPM.bw"
ME3_BW4="${ME3_DIR}/bigwig_CPM/MCF7_Tegto_H3K27me3_2_aln.CPM.bw"

OUTDIR="${ME3_DIR}/downstream/H3K27ac_H3K27me3_common_matrix"
mkdir -p "${OUTDIR}"

MATRIX_GZ="${OUTDIR}/matrix_common_H3K27ac_H3K27me3_center_6kb.gz"
MATRIX_TAB="${OUTDIR}/matrix_common_H3K27ac_H3K27me3_center_6kb.tab"

PROFILE_PNG="${OUTDIR}/MCF7_common_H3K27ac_H3K27me3_profile.png"
HEATMAP_PNG="${OUTDIR}/MCF7_common_H3K27ac_H3K27me3_heatmap.png"

# --------------------------------------------------
# Parameters
# --------------------------------------------------
UP=3000
DOWN=3000
BIN=25

# --------------------------------------------------
# Checks
# --------------------------------------------------
test -s "${REGIONS_BED}"

for f in \
  "${AC_BW1}" "${AC_BW2}" "${AC_BW3}" "${AC_BW4}" "${AC_BW5}" "${AC_BW6}" \
  "${ME3_BW1}" "${ME3_BW2}" "${ME3_BW3}" "${ME3_BW4}"
do
  test -s "${f}"
done

echo "Using regions:"
echo "  ${REGIONS_BED}"
echo
echo "Region count:"
wc -l "${REGIONS_BED}"
echo

# --------------------------------------------------
# computeMatrix on common regions
# --------------------------------------------------
computeMatrix reference-point \
  --referencePoint center \
  -R "${REGIONS_BED}" \
  -S \
    "${AC_BW1}" "${AC_BW2}" "${AC_BW3}" \
    "${AC_BW4}" "${AC_BW5}" "${AC_BW6}" \
    "${ME3_BW1}" "${ME3_BW2}" \
    "${ME3_BW3}" "${ME3_BW4}" \
  --samplesLabel \
    H3K27ac_Veh1 H3K27ac_Veh2 H3K27ac_Veh3 \
    H3K27ac_Tegto1 H3K27ac_Tegto2 H3K27ac_Tegto3 \
    H3K27me3_Veh1 H3K27me3_Veh2 \
    H3K27me3_Tegto1 H3K27me3_Tegto2 \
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
# Quick QC plots
# --------------------------------------------------
plotProfile \
  -m "${MATRIX_GZ}" \
  --perGroup \
  --plotType lines \
  --legendLocation upper-right \
  --refPointLabel "Center" \
  --yAxisLabel "Signal (CPM)" \
  --plotFileFormat png \
  -out "${PROFILE_PNG}"

plotHeatmap \
  -m "${MATRIX_GZ}" \
  --colorMap OrRd \
  --whatToShow 'heatmap and colorbar' \
  --refPointLabel "Center" \
  --zMin 0 \
  --missingDataColor white \
  --plotFileFormat png \
  -out "${HEATMAP_PNG}"

echo "Wrote quick QC plots:"
echo "  ${PROFILE_PNG}"
echo "  ${HEATMAP_PNG}"
