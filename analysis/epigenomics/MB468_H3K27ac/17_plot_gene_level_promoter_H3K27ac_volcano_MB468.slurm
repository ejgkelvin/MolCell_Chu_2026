#!/bin/bash
#SBATCH -J MB468_geneVol
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8000
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
RPLOT_ENV="/home/cc452/.conda/envs/rplot_env"

WORKDIR="/home/cc452/sicinskilab/cc452/MB468_H3K27ac"
cd "${WORKDIR}"

mkdir -p logs

source "${CONDA_BASE}/etc/profile.d/conda.sh"
set +u
conda activate "${RPLOT_ENV}"
set -u

Rscript 17_plot_gene_level_promoter_H3K27ac_volcano_MB468.R
