#!/bin/bash
#SBATCH -J H3K9me3_unionPeaks
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env

mkdir -p peaks/union

ls -lh peaks/macs2/*_peaks.broadPeak
wc -l peaks/macs2/*_peaks.broadPeak

cat peaks/macs2/*_peaks.broadPeak \
  | cut -f1-3 \
  | sort -k1,1 -k2,2n \
  > peaks/union/all_reps.broadPeaks.bed

bedtools merge -i peaks/union/all_reps.broadPeaks.bed > peaks/union/union_peaks.bed

echo "[OK] union peaks:"
wc -l peaks/union/union_peaks.bed
