#!/bin/bash
#SBATCH -J DU145_H3K27ac_motif
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -euo pipefail

mkdir -p logs
cd /home/cc452/sicinskilab/cc452/DU145_H3K27ac

FG="12_motif_promoter_GAIN/DU145_H3K27ac_GAIN_promoter.bed"
BG="12_motif_promoter_GAIN/DU145_H3K27ac_nonGAIN_promoter_background.bed"
OUT="12_motif_promoter_GAIN/homer_results"

mkdir -p "${OUT}"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate homer_env
set -u

which findMotifsGenome.pl

findMotifsGenome.pl \
  "${FG}" \
  hg38 \
  "${OUT}" \
  -bg "${BG}" \
  -size given \
  -mask \
  -p 2
