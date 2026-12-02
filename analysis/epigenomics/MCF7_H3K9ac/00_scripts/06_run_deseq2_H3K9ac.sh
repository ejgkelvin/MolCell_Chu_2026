#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-02:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH --job-name MCF7_H3K9ac_deseq2
#SBATCH -o logs/%j.deseq2.out
#SBATCH -e logs/%j.deseq2.err

set -eo pipefail
mkdir -p logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deseq2_env
set -u

Rscript 00_scripts/06_deseq2_H3K9ac.R
