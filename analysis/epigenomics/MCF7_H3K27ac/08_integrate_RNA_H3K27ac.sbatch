#!/bin/bash
#SBATCH -J MCF7_RNA_H3K27ac_int
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o slurm_RNAint_%j.out
#SBATCH -e slurm_RNAint_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deseq2_env
set -u

Rscript 08_integrate_RNA_H3K27ac.R
