#!/bin/bash
#SBATCH -J MCF7_H3K9me3_bamCov
#SBATCH -p short
#SBATCH -c 6
#SBATCH --mem=24G
#SBATCH -t 06:00:00
#SBATCH -o logs/%x.%A_%a.out
#SBATCH -e logs/%x.%A_%a.err
#SBATCH --array=1-4

set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env

mkdir -p qc

SAMPLES=(
  MCF7_Veh_H3K9me3_1
  MCF7_Veh_H3K9me3_2
  MCF7_Tegto_H3K9me3_1
  MCF7_Tegto_H3K9me3_2
)

s=${SAMPLES[$((SLURM_ARRAY_TASK_ID-1))]}
bam="${s}_aln.bam"
bw="${bam}.bw"

test -s "$bam"

# Recompute bigWig
bamCoverage \
  -b "$bam" \
  -o "$bw" \
  --binSize 25 \
  --normalizeUsing CPM \
  --numberOfProcessors ${SLURM_CPUS_PER_TASK}

# QC summary
bigWigInfo "$bw" > "qc/${s}.bigWigInfo.txt" || true

echo "[OK] $bw"
ls -lh "$bw"
