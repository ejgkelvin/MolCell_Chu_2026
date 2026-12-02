#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-04:00
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --job-name MCF7_H3K9ac_qc
#SBATCH -o logs/%j.qc.out
#SBATCH -e logs/%j.qc.err

set -eo pipefail
mkdir -p logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

BW=03_bigwig
OUT=04_deeptools_qc
mkdir -p "${OUT}"

multiBigwigSummary bins \
  -b ${BW}/MCF7_Veh_*_H3K9ac.CPM.bw ${BW}/MCF7_Tegto_*_H3K9ac.CPM.bw \
  -p ${SLURM_CPUS_PER_TASK:-8} \
  -o ${OUT}/multiBigwigSummary.npz \
  --outRawCounts ${OUT}/multiBigwigSummary.rawCounts.tsv

plotCorrelation -in ${OUT}/multiBigwigSummary.npz \
  --corMethod spearman --skipZeros \
  --whatToPlot heatmap --plotNumbers \
  -o ${OUT}/spearman.heatmap.pdf \
  --outFileCorMatrix ${OUT}/spearman.matrix.tsv

plotPCA -in ${OUT}/multiBigwigSummary.npz \
  -o ${OUT}/PCA.pdf \
  --outFileNameData ${OUT}/PCA.coordinates.tsv
