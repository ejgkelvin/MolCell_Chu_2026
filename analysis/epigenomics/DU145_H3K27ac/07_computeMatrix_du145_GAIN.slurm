#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-04:00
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH --job-name DU145_H3K27ac_cm_GAIN
#SBATCH -o logs/%j.cmGAIN.out
#SBATCH -e logs/%j.cmGAIN.err

set -eo pipefail
mkdir -p logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

BW=03_bigwig
BED=downstream/H3K27ac_GAIN_in_Tegto_padj0.05_lfc1.bed
OUT=07_deeptools_GAIN
mkdir -p "${OUT}"

THREADS=${SLURM_CPUS_PER_TASK:-8}

computeMatrix reference-point \
  --referencePoint center \
  -b 3000 -a 3000 \
  --binSize 25 \
  --sortRegions descend --sortUsing mean \
  --missingDataAsZero \
  -p "${THREADS}" \
  -R "${BED}" \
  -S \
    ${BW}/DU145_Veh_1.CPM.bw \
    ${BW}/DU145_Veh_2.CPM.bw \
    ${BW}/DU145_Veh_3.CPM.bw \
    ${BW}/DU145_Tegto_1.CPM.bw \
    ${BW}/DU145_Tegto_2.CPM.bw \
    ${BW}/DU145_Tegto_3.CPM.bw \
  -o "${OUT}/DU145_GAIN.matrix.gz" \
  --outFileNameMatrix "${OUT}/DU145_GAIN.matrix.tab" \
  --outFileSortedRegions "${OUT}/DU145_GAIN.sorted.bed"

plotHeatmap -m "${OUT}/DU145_GAIN.matrix.gz" \
  -out "${OUT}/DU145_GAIN.heatmap.pdf" \
  --zMax 50

plotProfile -m "${OUT}/DU145_GAIN.matrix.gz" \
  -out "${OUT}/DU145_GAIN.profile.pdf"

echo "[INFO] Done: $(date)"
