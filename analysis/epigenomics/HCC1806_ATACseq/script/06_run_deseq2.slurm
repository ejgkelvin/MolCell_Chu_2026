#!/bin/bash
#SBATCH -J HCC1806_ATAC_DESEQ2
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 03:00:00
#SBATCH -o 09_logs/%x.%j.out
#SBATCH -e 09_logs/%x.%j.err

export BASHRCSOURCED=1
set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deseq2_env

Rscript script/06_deseq2_HCC1806_ATAC_PF_vs_DMSO.R

conda deactivate
echo "Done."
