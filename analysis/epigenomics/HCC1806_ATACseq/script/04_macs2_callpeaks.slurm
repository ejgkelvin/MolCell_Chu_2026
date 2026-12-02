#!/bin/bash
#SBATCH -J HCC1806_ATAC_MACS2
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 10:00:00
#SBATCH -o 09_logs/%x.%j.out
#SBATCH -e 09_logs/%x.%j.err

export BASHRCSOURCED=1
set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate macs2_env

BAMS=(
  02_shift/HCC1806DMSO1_aln.tn5shift.bam
  02_shift/HCC1806DMSO2_aln.tn5shift.bam
  02_shift/HCC1806DMSO3_aln.tn5shift.bam
  02_shift/HCC1806PF1_aln.tn5shift.bam
  02_shift/HCC1806PF2_aln.tn5shift.bam
  02_shift/HCC1806PF3_aln.tn5shift.bam
)

mkdir -p 04_macs2

for b in "${BAMS[@]}"; do
  base=$(basename "$b" .bam)
  echo "[MACS2] $base"

  macs2 callpeak \
    -t "$b" \
    -f BAM \
    -g hs \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    -q 0.01 \
    -n "$base" \
    --outdir 04_macs2
done

conda deactivate
echo "Done."
