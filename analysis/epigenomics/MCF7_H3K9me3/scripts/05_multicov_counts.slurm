#!/bin/bash
#SBATCH -J H3K9me3_multicov
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env

mkdir -p counts

bedtools multicov \
  -bams MCF7_Veh_H3K9me3_1_aln.bam MCF7_Veh_H3K9me3_2_aln.bam \
        MCF7_Tegto_H3K9me3_1_aln.bam MCF7_Tegto_H3K9me3_2_aln.bam \
  -bed peaks/union/union_peaks.bed \
  > counts/union_peaks.multicov.tsv

echo "[OK] multicov rows:"
wc -l counts/union_peaks.multicov.tsv
