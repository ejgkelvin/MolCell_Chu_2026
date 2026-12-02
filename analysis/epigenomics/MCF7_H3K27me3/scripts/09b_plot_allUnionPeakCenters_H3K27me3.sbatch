#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=12G
#SBATCH -t 02:00:00
#SBATCH -J MCF7_H3K27me3_unionPlot
#SBATCH -o logs/MCF7_H3K27me3_unionPlot.%j.out
#SBATCH -e logs/MCF7_H3K27me3_unionPlot.%j.err

set -euo pipefail

cd /home/cc452/sicinskilab/cc452/MCF7_H3K27me3

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env
set -u

MATRIX_GZ="downstream/deeptools_all_union_centers/matrix_allUnion_center_6kb.gz"
OUTDIR="downstream/deeptools_all_union_centers"

PROFILE_PNG="${OUTDIR}/MCF7_H3K27me3_allUnion_center_profile.png"
HEATMAP_PNG="${OUTDIR}/MCF7_H3K27me3_allUnion_center_heatmap.png"

test -s "${MATRIX_GZ}"

plotProfile \
  -m "${MATRIX_GZ}" \
  --perGroup \
  --plotType lines \
  --colors dodgerblue dodgerblue red red \
  --legendLocation upper-right \
  --refPointLabel "Center" \
  --samplesLabel Veh_1 Veh_2 Tegto_1 Tegto_2 \
  --yAxisLabel "H3K27me3 signal (CPM)" \
  --plotFileFormat png \
  -out "${PROFILE_PNG}"

plotHeatmap \
  -m "${MATRIX_GZ}" \
  --colorMap OrRd \
  --whatToShow 'heatmap and colorbar' \
  --refPointLabel "Center" \
  --samplesLabel Veh_1 Veh_2 Tegto_1 Tegto_2 \
  --zMin 0 \
  --missingDataColor white \
  --plotFileFormat png \
  -out "${HEATMAP_PNG}"

echo "Wrote:"
echo "  ${PROFILE_PNG}"
echo "  ${HEATMAP_PNG}"
