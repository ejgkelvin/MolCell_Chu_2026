#!/bin/bash
#SBATCH -J MCF7_me3_bamCov_CPM
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 08:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -euo pipefail

# -------------------------
# Paths (run from MCF7_K27integ/)
# -------------------------
OUTDIR="../MCF7_H3K27me3/bigwig_CPM"
BAMDIR="../MCF7_H3K27me3/bam"
mkdir -p "${OUTDIR}" logs

# -------------------------
# Inputs (2 Veh + 2 Tegto)
# -------------------------
BAMS=(
  "${BAMDIR}/MCF7_Veh_H3K27me3_1_aln.bam"
  "${BAMDIR}/MCF7_Veh_H3K27me3_2_aln.bam"
  "${BAMDIR}/MCF7_Tegto_H3K27me3_1_aln.bam"
  "${BAMDIR}/MCF7_Tegto_H3K27me3_2_aln.bam"
)

# -------------------------
# Run bamCoverage (CPM)
# -------------------------
NPROC="${SLURM_CPUS_PER_TASK:-8}"

for bam in "${BAMS[@]}"; do
  if [[ ! -s "$bam" ]]; then
    echo "ERROR: missing BAM: $bam" >&2
    exit 1
  fi

  out="${OUTDIR}/$(basename "$bam" .bam).CPM.bw"
  echo "bamCoverage -> $out"

  conda run -n deeptools_env bamCoverage \
    -b "$bam" -o "$out" \
    --normalizeUsing CPM \
    --binSize 10 \
    --numberOfProcessors "$NPROC"
done

echo "Done. Outputs in: ${OUTDIR}"
ls -lh "${OUTDIR}"
