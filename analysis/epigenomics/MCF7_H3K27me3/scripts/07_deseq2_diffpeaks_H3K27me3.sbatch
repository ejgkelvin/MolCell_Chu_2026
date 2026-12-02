#!/bin/bash
#SBATCH -J DESeq2_K27me3
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o logs/slurm_deseq2_%j.out
#SBATCH -e logs/slurm_deseq2_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deseq2_env
set -u

Rscript scripts/07_deseq2_diffpeaks_H3K27me3.R
