#!/bin/bash
#SBATCH -J DU145_H3K27ac_enrich
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -euo pipefail

mkdir -p logs
cd /home/cc452/sicinskilab/cc452/DU145_H3K27ac

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate rplot_env
set -u

Rscript 18_H3K27ac_genelevel_enrichment.R
