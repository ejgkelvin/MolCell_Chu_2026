#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-8:00
#SBATCH -n 1
#SBATCH --cpus-per-task=12
#SBATCH --mem=20G
#SBATCH --job-name=cm_allBeds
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

# Safe globbing (no error if no match)
shopt -s nullglob
# If your filenames' case varies (Ctr vs CTR), uncomment:
# shopt -s nocaseglob

# Collect bigWigs
CTRS=(./*Ctr*.bw)
E1S=(./*E1*.bw)
TRACKS=("${CTRS[@]}" "${E1S[@]}")
if (( ${#TRACKS[@]} == 0 )); then
  echo "ERROR: No .bw files matched '*Ctr*.bw' or '*E1*.bw' in $(pwd)"
  exit 1
fi

# Collect BEDs and select for this array index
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

echo "== Running computeMatrix on: $BED =="
echo "Tracks (${#TRACKS[@]}):"
printf '  %s\n' "${TRACKS[@]}"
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




