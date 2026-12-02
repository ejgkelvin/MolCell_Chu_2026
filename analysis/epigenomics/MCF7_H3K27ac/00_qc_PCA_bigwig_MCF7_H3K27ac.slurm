#!/bin/bash
#SBATCH -J MCF7_H3K27ac_PCA
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -o logs/MCF7_H3K27ac_PCA.%j.out
#SBATCH -e logs/MCF7_H3K27ac_PCA.%j.err

set -eo pipefail
mkdir -p qc_bigwig/deeptools logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

multiBigwigSummary bins \
  --bwfiles \
    03_bigwig/MCF7_Veh_1.CPM.bw \
    03_bigwig/MCF7_Veh_2.CPM.bw \
    03_bigwig/MCF7_Veh_3.CPM.bw \
    03_bigwig/MCF7_Tegto_1.CPM.bw \
    03_bigwig/MCF7_Tegto_2.CPM.bw \
    03_bigwig/MCF7_Tegto_3.CPM.bw \
  --labels \
    Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3 \
  --binSize 10000 \
  --numberOfProcessors 4 \
  -out qc_bigwig/deeptools/H3K27ac_bins10kb_6.npz \
  --outRawCounts qc_bigwig/deeptools/H3K27ac_bins10kb_6.raw.tsv

plotPCA \
  -in qc_bigwig/deeptools/H3K27ac_bins10kb_6.npz \
  -o qc_bigwig/deeptools/H3K27ac_PCA_bins10kb.png \
  --labels Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3

plotCorrelation \
  -in qc_bigwig/deeptools/H3K27ac_bins10kb_6.npz \
  --corMethod spearman \
  --whatToPlot heatmap \
  --plotNumbers \
  -o qc_bigwig/deeptools/H3K27ac_corr_spearman_heatmap.png \
  --outFileCorMatrix qc_bigwig/deeptools/H3K27ac_corr_spearman_matrix.tsv
