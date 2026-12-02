#!/usr/bin/env bash
# Submit one Slurm job per BAM, calling your existing batch_bamCoverage_hg38.sh

# ---- CONFIG ----
IN_DIR="/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/ToBeDoneBamCoverage"
OUT_DIR="/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/bigwigs"
SCRIPT="/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/batch_bamCoverage_hg38.sh"

PARTITION="short"
TIME="0-8:00"          # walltime
CPUS=10                # threads per job (read by batch script as $SLURM_CPUS_PER_TASK)
MEM="20G"              # total memory per job
SLEEP=0.2              # small pause between submissions
# -----------------

set -euo pipefail

mkdir -p "$OUT_DIR"

# expand safely; if no BAMs, don't submit a bogus job
shopt -s nullglob
BAMS=( "$IN_DIR"/*.bam )

if (( ${#BAMS[@]} == 0 )); then
  echo "No BAMs found in: $IN_DIR"
  exit 0
fi

echo "Found ${#BAMS[@]} BAMs in $IN_DIR"
echo "Submitting to partition=$PARTITION time=$TIME cpus=$CPUS mem=$MEM"
echo "Wrapper: $SCRIPT"
echo

for BAM in "${BAMS[@]}"; do
  base="$(basename -- "$BAM")"
  base="${base%.bam}"
  safe_base="${base//[^[:alnum:]_.-]/_}"   # sanitize just in case

  sbatch \
    -p "$PARTITION" -t "$TIME" -c "$CPUS" --mem="$MEM" \
    --job-name="bamCov_${safe_base}" \
    --chdir="$(dirname "$SCRIPT")" \
    --output="${OUT_DIR}/${safe_base}.%j.out" \
    --error="${OUT_DIR}/${safe_base}.%j.err" \
    --wrap="bash $(basename "$SCRIPT") '$BAM'"

  echo "Submitted: $safe_base"
  sleep "$SLEEP"
done

