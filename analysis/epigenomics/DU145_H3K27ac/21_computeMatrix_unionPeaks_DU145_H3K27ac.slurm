#!/bin/bash
#SBATCH -J DU145_H3K27ac_unionCM
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=24G
#SBATCH -t 06:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -euo pipefail

mkdir -p logs
cd /home/cc452/sicinskilab/cc452/DU145_H3K27ac

OUTDIR="13_unionPeaks_matrix"
mkdir -p "${OUTDIR}"

REGIONS="downstream/union_peaks.bed"

BW=(
  "03_bigwig/DU145_Veh_1.CPM.bw"
  "03_bigwig/DU145_Veh_2.CPM.bw"
  "03_bigwig/DU145_Veh_3.CPM.bw"
  "03_bigwig/DU145_Tegto_1.CPM.bw"
  "03_bigwig/DU145_Tegto_2.CPM.bw"
  "03_bigwig/DU145_Tegto_3.CPM.bw"
)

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
  --samplesLabel DU145_Veh_1 DU145_Veh_2 DU145_Veh_3 DU145_Tegto_1 DU145_Tegto_2 DU145_Tegto_3 \
  -o "${OUTDIR}/DU145_H3K27ac_unionPeaks.matrix.gz" \
  --outFileNameMatrix "${OUTDIR}/DU145_H3K27ac_unionPeaks.matrix.tab" \
  --outFileSortedRegions "${OUTDIR}/DU145_H3K27ac_unionPeaks.sortedRegions.bed"
