#!/bin/bash
#SBATCH -J H3K9me3_macs2
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 06:00:00
#SBATCH -o logs/%x.%A_%a.out
#SBATCH -e logs/%x.%A_%a.err
#SBATCH --array=1-4

set -eo pipefail
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate macs2_env

mkdir -p peaks/macs2

SAMPLES=(
  MCF7_Veh_H3K9me3_1
  MCF7_Veh_H3K9me3_2
  MCF7_Tegto_H3K9me3_1
  MCF7_Tegto_H3K9me3_2
)

s=${SAMPLES[$((SLURM_ARRAY_TASK_ID-1))]}
bam="${s}_aln.bam"
test -s "$bam"

macs2 callpeak \
  -t "$bam" \
  -f BAMPE -g hs \
  -n "$s" \
  --outdir peaks/macs2 \
  --broad --broad-cutoff 0.01

echo "[OK] $s peaks:"
wc -l peaks/macs2/${s}_peaks.broadPeak || true
