#!/bin/bash
#SBATCH -J BWcorr_K27me3
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -o logs/slurm_bwCorr_%j.out
#SBATCH -e logs/slurm_bwCorr_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env
set -u

mkdir -p qc_bigwig/deeptools

BWS=(
  bigwig/MCF7_Veh_H3K27me3_1_aln.bam.bw
  bigwig/MCF7_Veh_H3K27me3_2_aln.bam.bw
  bigwig/MCF7_Tegto_H3K27me3_1_aln.bam.bw
  bigwig/MCF7_Tegto_H3K27me3_2_aln.bam.bw
)

multiBigwigSummary bins -b "${BWS[@]}" -bs 10000 \
  -o qc_bigwig/deeptools/H3K27me3_bins10kb.npz \
  --outRawCounts qc_bigwig/deeptools/H3K27me3_bins10kb.raw.tsv

plotCorrelation -in qc_bigwig/deeptools/H3K27me3_bins10kb.npz \
  --corMethod spearman --whatToPlot heatmap --plotNumbers \
  -o qc_bigwig/deeptools/H3K27me3_corr_spearman_heatmap.png \
  --outFileCorMatrix qc_bigwig/deeptools/H3K27me3_corr_spearman_matrix.tsv

plotPCA -in qc_bigwig/deeptools/H3K27me3_bins10kb.npz \
  -o qc_bigwig/deeptools/H3K27me3_PCA_bins10kb.png
