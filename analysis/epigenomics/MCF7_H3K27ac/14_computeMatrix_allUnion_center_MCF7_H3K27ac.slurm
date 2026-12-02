#!/bin/bash
#SBATCH -J MCF7_ac_allUnion
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=24G
#SBATCH -t 08:00:00
#SBATCH -o logs/MCF7_H3K27ac_allUnion.%j.out
#SBATCH -e logs/MCF7_H3K27ac_allUnion.%j.err

set -eo pipefail

mkdir -p downstream/deeptools_all_union_centers logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

REGIONS="counts/H3K27ac_union_peaks.bed"
OUTDIR="downstream/deeptools_all_union_centers"

computeMatrix reference-point \
  --referencePoint center \
  -R "$REGIONS" \
  -S \
    03_bigwig/MCF7_Veh_1.CPM.bw \
    03_bigwig/MCF7_Veh_2.CPM.bw \
    03_bigwig/MCF7_Veh_3.CPM.bw \
    03_bigwig/MCF7_Tegto_1.CPM.bw \
    03_bigwig/MCF7_Tegto_2.CPM.bw \
    03_bigwig/MCF7_Tegto_3.CPM.bw \
  --samplesLabel \
    Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3 \
  -a 3000 \
  -b 3000 \
  --binSize 25 \
  --skipZeros \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  --numberOfProcessors 4 \
  -o "${OUTDIR}/matrix_allUnion_center_6kb.gz" \
  --outFileNameMatrix "${OUTDIR}/allUnion_center_6kb.matrix.tab" \
  --outFileSortedRegions "${OUTDIR}/allUnion_center_6kb.sortedRegions.bed"

echo "Wrote:"
echo "  ${OUTDIR}/matrix_allUnion_center_6kb.gz"
echo "  ${OUTDIR}/allUnion_center_6kb.matrix.tab"
echo "  ${OUTDIR}/allUnion_center_6kb.sortedRegions.bed"
