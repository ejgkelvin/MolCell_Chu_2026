#!/bin/bash
#SBATCH -J DU145_replotSigHM
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -euo pipefail

mkdir -p logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate rplot_env
set -u

cd /home/cc452/sicinskilab/cc452/DU145_H3K27ac

Rscript 13_replot_signal_GAIN_LOSS_heatmaps.R
