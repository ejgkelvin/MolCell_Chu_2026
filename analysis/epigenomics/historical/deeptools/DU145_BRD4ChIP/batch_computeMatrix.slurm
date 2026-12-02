#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-8:00
#SBATCH -n 1
#SBATCH --cpus-per-task=12
#SBATCH --mem=20G
#SBATCH --job-name=cm_allBeds
# SBATCH --array=0-6                  # <-- set this once you know how many BEDs
#SBATCH -o %A_%a.out
#SBATCH -e %A_%a.err
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

set -euo pipefail

# Optional env
# source /path/to/miniconda3/etc/profile.d/conda.sh
# conda activate deeptools_env

BIN=20
UP=2000
DOWN=2000
THREADS=${SLURM_CPUS_PER_TASK:-12}
OUTDIR="matrices"
mkdir -p "$OUTDIR"

shopt -s nullglob

# -------------------------
# Collect ONLY DMSO1-3, PF1-3
# -------------------------
DMSO=(./DMSO[1-3]_aln.bam.bw)
PF=(./PF[1-3]_aln.bam.bw)
TRACKS=("${DMSO[@]}" "${PF[@]}")

if (( ${#TRACKS[@]} == 0 )); then
  echo "ERROR: No DMSO1-3 or PF1-3 bigWig files found in $(pwd)"
  exit 1
fi

echo "Using these bigWigs:"
printf '  %s\n' "${TRACKS[@]}"

# -------------------------
# BED → one per array task
# -------------------------
BEDS=(./*.bed)
if (( ${#BEDS[@]} == 0 )); then
  echo "ERROR: No .bed files found in $(pwd)"
  exit 1
fi

IDX=${SLURM_ARRAY_TASK_ID:-0}
if (( IDX < 0 || IDX >= ${#BEDS[@]} )); then
  echo "ERROR: SLURM_ARRAY_TASK_ID=$IDX out of range (0..$((${#BEDS[@]}-1)))"
  exit 1
fi

BED="${BEDS[$IDX]}"
BASE="$(basename "${BED%.bed}")"
OUT_MAT="$OUTDIR/${BASE}_2k_matrix.gz"
OUT_BED="$OUTDIR/${BASE}_2k_sortedRegions.bed"

echo "== Running computeMatrix on BED: $BED =="
echo "CPUs: $THREADS"

computeMatrix reference-point \
  --referencePoint center \
  -b "$UP" -a "$DOWN" \
  -R "$BED" \
  -S "${TRACKS[@]}" \
  --binSize "$BIN" \
  --skipZeros \
  --averageTypeBins mean \
  --smartLabels \
  --sortRegions keep \
  --missingDataAsZero \
  --numberOfProcessors "$THREADS" \
  -o "$OUT_MAT" \
  --outFileSortedRegions "$OUT_BED"

echo "Done → $OUT_MAT ; regions → $OUT_BED"





