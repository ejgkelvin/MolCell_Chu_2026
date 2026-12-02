#!/bin/bash
#SBATCH -J H3K9me3_DESeq2
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deseq2_env

mkdir -p deseq2
Rscript scripts/06_deseq2_peaks.R
