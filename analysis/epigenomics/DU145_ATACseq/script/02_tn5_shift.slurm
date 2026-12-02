#!/bin/bash
#SBATCH -J DU145_ATAC_SHIFT
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 10:00:00
#SBATCH -o 09_logs/%x.%j.out
#SBATCH -e 09_logs/%x.%j.err

export BASHRCSOURCED=1
set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env

# samtools must be available; if not, we pull it from bowtie_env just for sorting/indexing
if ! command -v samtools >/dev/null 2>&1; then
  echo "samtools not in deeptools_env; using bowtie_env samtools via explicit path"
  SAMTOOLS="$HOME/.conda/envs/bowtie_env/bin/samtools"
else
  SAMTOOLS="$(command -v samtools)"
fi

BAMS=(
  DU145DMSO1_aln.bam DU145DMSO2_aln.bam DU145DMSO3_aln.bam
  DU145PF1_aln.bam   DU145PF2_aln.bam   DU145PF3_aln.bam
)

mkdir -p 02_shift

for b in "${BAMS[@]}"; do
  base="${b%.bam}"
  tmp="02_shift/${base}.tn5shift.unsorted.bam"
  out="02_shift/${base}.tn5shift.bam"

  echo "[ATACshift] $b -> $tmp"
  alignmentSieve \
    -b "$b" \
    -o "$tmp" \
    --ATACshift \
    --numberOfProcessors 8

  echo "[sort] $tmp -> $out"
  "$SAMTOOLS" sort -@ 8 -m 2G -o "$out" "$tmp"
  rm -f "$tmp"

  echo "[index] $out"
  "$SAMTOOLS" index "$out"
done

conda deactivate
echo "Done."
