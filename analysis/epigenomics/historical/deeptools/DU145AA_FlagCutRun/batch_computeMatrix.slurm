#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-8:00
#SBATCH -n 1
#SBATCH --cpus-per-task=12
#SBATCH --mem=20G
#SBATCH --job-name=cm_allBeds
#SBATCH --array=0-2                 # adjust to number of BEDs
#SBATCH -o %A_%a.out
#SBATCH -e %A_%a.err
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

set -euo pipefail

BIN=20
UP=2000
DOWN=2000
THREADS=${SLURM_CPUS_PER_TASK:-12}
OUTDIR="matrices"
mkdir -p "$OUTDIR"

shopt -s nullglob

########################################
# Collect ONLY WT2, WT3, AA1, AA3
########################################
TRACKS=(
  ./WT2_aln.bam.bw
  ./WT3_aln.bam.bw
  ./AA1_aln.bam.bw
  ./AA3_aln.bam.bw
)

# Remove any that don't actually exist (in case one is missing)
VALID_TRACKS=()
for f in "${TRACKS[@]}"; do
  [[ -f "$f" ]] && VALID_TRACKS+=("$f")
done
TRACKS=("${VALID_TRACKS[@]}")

if (( ${#TRACKS[@]} == 0 )); then
  echo "ERROR: None of WT2/WT3/AA1/AA3 bigWig files found in $(pwd)"
  exit 1
fi

echo "Using these bigWigs:"
printf '  %s\n' "${TRACKS[@]}"

########################################
# BED → one per array task
########################################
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






