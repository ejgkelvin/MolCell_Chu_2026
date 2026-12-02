#!/bin/bash
#SBATCH -J H3K9me3_deepToolsQC
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env

mkdir -p qc

multiBamSummary bins \
  -b MCF7_Veh_H3K9me3_1_aln.bam MCF7_Veh_H3K9me3_2_aln.bam \
     MCF7_Tegto_H3K9me3_1_aln.bam MCF7_Tegto_H3K9me3_2_aln.bam \
  -o qc/H3K9me3.multiBamSummary.npz \
  --binSize 10000 \
  --numberOfProcessors 8

plotCorrelation \
  -in qc/H3K9me3.multiBamSummary.npz \
  --corMethod pearson --whatToPlot heatmap \
  --skipZeros --plotNumbers \
  -o qc/H3K9me3.plotCorrelation.pearson.heatmap.pdf \
  --outFileCorMatrix qc/H3K9me3.pearson.matrix.tsv

plotPCA \
  -in qc/H3K9me3.multiBamSummary.npz \
  -o qc/H3K9me3.plotPCA.pdf

echo "[OK] deepTools correlation/PCA done."
