#!/usr/bin/env bash
set -euo pipefail

# Activate conda env
if [ -f "$HOME/.conda/etc/profile.d/conda.sh" ]; then
  # shellcheck disable=SC1091
  source "$HOME/.conda/etc/profile.d/conda.sh"
else
  eval "$(conda shell.bash hook)"
fi
conda activate deeptools_env

BAM="${1:?BAM path missing}"
[ -f "$BAM" ] || { echo "ERROR: BAM not found: $BAM" >&2; exit 2; }

OUT_DIR="/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/bigwigs"
mkdir -p "$OUT_DIR"

# threads
NPROC="${SLURM_CPUS_PER_TASK:-10}"

# ensure bamCoverage exists
command -v bamCoverage >/dev/null 2>&1 || { echo "ERROR: bamCoverage not found" >&2; exit 3; }
bamCoverage --version

base="$(basename -- "$BAM")"
base="${base%.bam}"
safe_base="${base//[^[:alnum:]_.-]/_}"
OUT="${OUT_DIR}/${safe_base}.bw"

if [[ -s "$OUT" ]]; then
  echo "Skip (exists): $OUT"
  exit 0
fi

[[ -f "${BAM}.bai" ]] || echo "WARNING: ${BAM}.bai missing"

# Detect paired-end (>=1 alignment with 'paired' flag set)
is_paired=0
if command -v samtools >/dev/null 2>&1; then
  (( $(samtools view -c -f 1 "$BAM") > 0 )) && is_paired=1
fi

echo "Processing: $BAM  (paired-end: $is_paired) -> $OUT"

args=(
  --bam "$BAM"
  --outFileName "$OUT"
  --binSize 20
  --numberOfProcessors "$NPROC"
  --normalizeUsing RPGC
  --effectiveGenomeSize 2913022398   # hg38
  --smoothLength 250
  --centerReads
)

# Only for single-end
if [[ "$is_paired" -eq 0 ]]; then
  args+=( --extendReads 150 )
fi

bamCoverage "${args[@]}"

