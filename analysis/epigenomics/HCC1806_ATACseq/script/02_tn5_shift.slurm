#!/bin/bash
#SBATCH -J HCC1806_ATAC_SHIFT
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

# Use samtools from bowtie_env explicitly (known to exist)
SAMTOOLS="$HOME/.conda/envs/bowtie_env/bin/samtools"
[ -x "$SAMTOOLS" ] || { echo "ERROR: samtools not found at $SAMTOOLS"; exit 1; }

BAMS=(
  HCC1806DMSO1_aln.bam HCC1806DMSO2_aln.bam HCC1806DMSO3_aln.bam
  HCC1806PF1_aln.bam   HCC1806PF2_aln.bam   HCC1806PF3_aln.bam
)

mkdir -p 02_shift

for b in "${BAMS[@]}"; do
  base="${b%.bam}"
  tmp="02_shift/${base}.tn5shift.unsorted.bam"
  out="02_shift/${base}.tn5shift.bam"

  echo "[ATACshift] $b -> $tmp"
  alignmentSieve -b "$b" -o "$tmp" --ATACshift --numberOfProcessors 8

  echo "[sort] $tmp -> $out"
  "$SAMTOOLS" sort -@ 8 -m 2G -o "$out" "$tmp"
  rm -f "$tmp"

  echo "[index] $out"
  "$SAMTOOLS" index "$out"
done

conda deactivate
echo "Done."
