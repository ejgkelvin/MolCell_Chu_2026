#!/bin/bash
set -euo pipefail

mkdir -p logs macs2_corrected

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate macs2_env
set -u

run_macs2 () {
  local IP="$1"
  local CTRL="$2"
  local sample
  sample=$(basename "$IP" .sorted.bam)

  echo "======================================"
  echo "Processing $sample"
  echo "IP   : $IP"
  echo "CTRL : $CTRL"
  echo "======================================"

  mkdir -p "macs2_corrected/${sample}"

  macs2 callpeak \
    -t "$IP" \
    -c "$CTRL" \
    -f BAMPE \
    -g hs \
    -n "$sample" \
    --outdir "macs2_corrected/${sample}" \
    -q 0.01 \
    --keep-dup all \
    > "logs/${sample}.macs2.out" \
    2> "logs/${sample}.macs2.err"

  echo "Finished $sample"
}

IP_BAMS=(
  "corrected_names/bam/DU145_Veh_1.sorted.bam"
  "corrected_names/bam/DU145_Veh_2.sorted.bam"
  "corrected_names/bam/DU145_Veh_3.sorted.bam"
  "corrected_names/bam/DU145_Tegto_1.sorted.bam"
  "corrected_names/bam/DU145_Tegto_2.sorted.bam"
  "corrected_names/bam/DU145_Tegto_3.sorted.bam"
)

CTRL_BAMS=(
  "corrected_names/bam/DMSOInput_aln.bam"
  "corrected_names/bam/DMSOInput_aln.bam"
  "corrected_names/bam/DMSOInput_aln.bam"
  "corrected_names/bam/PFInput_aln.bam"
  "corrected_names/bam/PFInput_aln.bam"
  "corrected_names/bam/PFInput_aln.bam"
)

for BAM in "${IP_BAMS[@]}"; do
  [[ -f "$BAM" ]] || { echo "Missing IP BAM: $BAM"; exit 1; }
done
for BAM in "${CTRL_BAMS[@]}"; do
  [[ -f "$BAM" ]] || { echo "Missing CTRL BAM: $BAM"; exit 1; }
done

# run 2 at a time on a 4-core interactive node
for ((i=0; i<${#IP_BAMS[@]}; i+=2)); do
  run_macs2 "${IP_BAMS[$i]}" "${CTRL_BAMS[$i]}" &
  if (( i+1 < ${#IP_BAMS[@]} )); then
    run_macs2 "${IP_BAMS[$i+1]}" "${CTRL_BAMS[$i+1]}" &
  fi
  wait
done

echo "All MACS2 jobs finished."
