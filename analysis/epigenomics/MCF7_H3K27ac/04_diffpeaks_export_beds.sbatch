#!/bin/bash
#SBATCH -J H3K27ac_exportBED
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 00:30:00
#SBATCH -o slurm_exportBED_%j.out
#SBATCH -e slurm_exportBED_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deseq2_env
set -u

Rscript 04_diffpeaks_export_beds.R
