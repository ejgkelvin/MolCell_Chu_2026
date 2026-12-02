#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-8:00
#SBATCH -n 1
#SBATCH --cpus-per-task=12
#SBATCH --mem=20G
#SBATCH --job-name=cm_allBeds
#SBATCH -o %A_%a.out
#SBATCH -e %A_%a.err
#SBATCH --array=0-0%8                 # override at submit time
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

set -euo pipefail

# Optional env
# source /home/cc452/.conda/etc/profile.d/conda.sh
# conda activate deeptools_env

BIN=20
UP=2000
DOWN=2000
THREADS=${SLURM_CPUS_PER_TASK:-12}
OUTDIR="matrices"
mkdir -p "$OUTDIR"

# -------- Region files (bed/narrowPeak/broadPeak/gappedPeak + .gz), deterministic order --------
mapfile -d '' BEDS < <(
  find . -maxdepth 1 -type f \
    -regextype posix-extended \
    -iregex '.*/[^/]+\.(bed|narrowPeak|broadPeak|gappedPeak)(\.gz)?$' -print0 \
  | sort -zV
)
NBEDS=${#BEDS[@]}
if (( NBEDS == 0 )); then
  echo "ERROR: No region files found in $(pwd)"
  echo "Expect: *.bed|*.narrowPeak|*.broadPeak|*.gappedPeak (+ .gz)"; exit 1
fi

# -------- BigWigs in strict order: Veh → JQ1 → PF (excl PFJQ1) → PFJQ1 --------
readarray -d '' VEH < <(
  find . -maxdepth 1 -type f -name '*Veh*BRD4*.bw' -print0 | sort -zV || true
)
readarray -d '' JQ1 < <(
  find . -maxdepth 1 -type f -name '*JQ1*BRD4*.bw' -print0 | sort -zV || true
)
readarray -d '' PF  < <(
  find . -maxdepth 1 -type f -name '*PF*BRD4*.bw' ! -name '*PFJQ1*' -print0 | sort -zV || true
)
readarray -d '' PFJQ1 < <(
  find . -maxdepth 1 -type f -name '*PFJQ1*BRD4*.bw' -print0 | sort -zV || true
)

declare -A seen=()
TRACKS=()
for x in "${VEH[@]}" "${JQ1[@]}" "${PF[@]}" "${PFJQ1[@]}"; do
  [[ -n "${x:-}" ]] || continue
  if [[ -z "${seen[$x]:-}" ]]; then
    TRACKS+=("$x")
    seen[$x]=1
  fi
done
if (( ${#TRACKS[@]} == 0 )); then
  echo "ERROR: No *.bw matched (*Veh|*JQ1|*PF|*PFJQ1)*BRD4*.bw"; exit 1
fi

# -------- Pick region by array index (GRACEFUL SKIP) --------
IDX=${SLURM_ARRAY_TASK_ID:-0}
if (( IDX < 0 || IDX >= NBEDS )); then
  echo "SKIP: SLURM_ARRAY_TASK_ID=$IDX out of range for NBEDS=$NBEDS; exiting 0"
  exit 0
fi

BED="${BEDS[$IDX]}"
[[ -f "$BED" ]] || { echo "ERROR: Selected region file missing: '$BED'"; exit 1; }

# Base name (strip .gz and known suffixes)
name="$(basename "$BED")"; [[ "$name" == *.gz ]] && name="${name%.gz}"
case "$name" in
  *.bed)        BASE="${name%.bed}" ;;
  *.narrowPeak) BASE="${name%.narrowPeak}" ;;
  *.broadPeak)  BASE="${name%.broadPeak}" ;;
  *.gappedPeak) BASE="${name%.gappedPeak}" ;;
  *)            BASE="${name%.*}" ;;
esac

OUT_MAT="$OUTDIR/${BASE}_2k_matrix.gz"
OUT_BED="$OUTDIR/${BASE}_2k_sortedRegions.bed"

# -------- Logging --------
echo "== Running computeMatrix =="
echo "Host: $(hostname) | Date: $(date)"
echo "computeMatrix: $(computeMatrix --version 2>&1 || true)"
echo "Region[$IDX/$((NBEDS-1))]: $BED"
echo "Tracks (${#TRACKS[@]}) in order Veh → JQ1 → PF → PFJQ1:"
printf '  %s\n' "${TRACKS[@]}"
echo "CPUs: $THREADS  |  Window: -$UP/+${DOWN}  |  Bin: $BIN"

# -------- Run --------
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

