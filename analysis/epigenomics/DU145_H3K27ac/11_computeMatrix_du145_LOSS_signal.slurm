#!/bin/bash
#SBATCH -J DU145_cmLOSSsig
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -euo pipefail

mkdir -p logs 07_deeptools_LOSS_signal

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

cd /home/cc452/sicinskilab/cc452/DU145_H3K27ac

computeMatrix reference-point \
  --referencePoint center \
  -S \
    03_bigwig/DU145_Veh_1.CPM.bw \
    03_bigwig/DU145_Veh_2.CPM.bw \
    03_bigwig/DU145_Veh_3.CPM.bw \
    03_bigwig/DU145_Tegto_1.CPM.bw \
    03_bigwig/DU145_Tegto_2.CPM.bw \
    03_bigwig/DU145_Tegto_3.CPM.bw \
  -R signal_defined/DU145_H3K27ac_LOSS_rawP0.05.bed \
  -b 2000 \
  -a 2000 \
  --binSize 50 \
  --skipZeros \
  --sortRegions descend \
  -o 07_deeptools_LOSS_signal/DU145_LOSS_signal.matrix.gz \
  --outFileSortedRegions 07_deeptools_LOSS_signal/DU145_LOSS_signal.sorted.bed

plotHeatmap \
  -m 07_deeptools_LOSS_signal/DU145_LOSS_signal.matrix.gz \
  -out 07_deeptools_LOSS_signal/DU145_LOSS_signal.heatmap.pdf \
  --colorMap OrRd \
  --whatToShow 'heatmap and colorbar' \
  --samplesLabel Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3

plotProfile \
  -m 07_deeptools_LOSS_signal/DU145_LOSS_signal.matrix.gz \
  -out 07_deeptools_LOSS_signal/DU145_LOSS_signal.profile.pdf \
  --perGroup \
  --samplesLabel Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3
