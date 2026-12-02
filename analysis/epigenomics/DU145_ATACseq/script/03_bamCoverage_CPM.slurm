#!/bin/bash
#SBATCH -J DU145_ATAC_BW
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=28G
#SBATCH -t 10:00:00
#SBATCH -o 09_logs/%x.%j.out
#SBATCH -e 09_logs/%x.%j.err

export BASHRCSOURCED=1
set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env

BAMS=(
  02_shift/DU145DMSO1_aln.tn5shift.bam
  02_shift/DU145DMSO2_aln.tn5shift.bam
  02_shift/DU145DMSO3_aln.tn5shift.bam
  02_shift/DU145PF1_aln.tn5shift.bam
  02_shift/DU145PF2_aln.tn5shift.bam
  02_shift/DU145PF3_aln.tn5shift.bam
)

mkdir -p 03_bw

for b in "${BAMS[@]}"; do
  base=$(basename "$b" .bam)
  out="03_bw/${base}.CPM.bw"
  echo "[bamCoverage] $b -> $out"

  bamCoverage \
    -b "$b" \
    -o "$out" \
    --binSize 10 \
    --normalizeUsing CPM \
    --extendReads \
    --ignoreDuplicates \
    --numberOfProcessors 8
done

conda deactivate
echo "Done."
