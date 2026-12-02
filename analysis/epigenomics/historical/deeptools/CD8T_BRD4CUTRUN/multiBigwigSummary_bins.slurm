#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-4:00
#SBATCH -n 4
#SBATCH --mem=16G
#SBATCH --job-name=mBS_bins_CD8T_BRD4_VehPF_mm10
#SBATCH -o %j.multiBWS.out
#SBATCH -e %j.multiBWS.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

# Optional conda:
# source ~/.bashrc
# conda activate deeptools_env

which multiBigwigSummary
multiBigwigSummary --version || true

BINS_BED="mm10_1kb_bins.bed"
[[ -f "$BINS_BED" ]] || { echo "ERROR: bins BED not found: $BINS_BED"; exit 1; }

# ---- Collect bigWigs: Veh → PF (exclude JQ1 and PFJQ1) ----
readarray -d '' VEH < <(
  find . -maxdepth 1 -type f -name 'CD8T_Veh_*BRD4*.bw' -print0 | sort -zV || true
)
readarray -d '' PF < <(
  find . -maxdepth 1 -type f -name 'CD8T_PF_*BRD4*.bw' ! -name '*PFJQ1*' -print0 | sort -zV || true
)

TRACKS=()
TRACKS+=("${VEH[@]}")
TRACKS+=("${PF[@]}")

if (( ${#TRACKS[@]} == 0 )); then
  echo "ERROR: No Veh/PF bigWigs found (expected CD8T_Veh_*BRD4*.bw and/or CD8T_PF_*BRD4*.bw)."
  exit 1
fi

# ---- Build labels: Veh_1, PF_2, etc. ----
LABELS=()
for f in "${TRACKS[@]}"; do
  base="$(basename "$f")"
  if [[ "$base" =~ CD8T_([A-Za-z0-9]+)_([0-9]+)_BRD4 ]]; then
    LABELS+=("${BASH_REMATCH[1]}_${BASH_REMATCH[2]}")
  else
    LABELS+=("${base%.*}")
  fi
done

echo "Using bins: $BINS_BED"
echo "Tracks (${#TRACKS[@]}) in order Veh → PF:"
printf '  %s\n' "${TRACKS[@]}"
echo "Labels:"
printf '  %s\n' "${LABELS[@]}"

OUT_NPZ="CD8T_BRD4_VehPF_mm10_bins_signals.npz"
OUT_TAB="CD8T_BRD4_VehPF_mm10_bins_signals.tab"

multiBigwigSummary BED-file \
  --bwfiles "${TRACKS[@]}" \
  --labels "${LABELS[@]}" \
  --BED "$BINS_BED" \
  --outFileName "$OUT_NPZ" \
  --outRawCounts "$OUT_TAB"

echo "Done → $OUT_NPZ"
echo "Raw counts → $OUT_TAB"







