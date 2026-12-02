#!/bin/bash
set -euo pipefail

mkdir -p logs bigwig_corrected

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

run_bw () {
  local BAM="$1"
  local sample
  sample=$(basename "$BAM" .bam)
  sample=$(basename "$sample" .sorted)

  echo "Processing $sample"

  bamCoverage \
    -b "$BAM" \
    -o "bigwig_corrected/${sample}.CPM.bw" \
    --outFileFormat bigwig \
    --binSize 10 \
    --normalizeUsing CPM \
    --extendReads \
    --centerReads \
    --ignoreDuplicates \
    -p 2 \
    > "logs/${sample}.bamCoverage.out" \
    2> "logs/${sample}.bamCoverage.err"

  echo "Finished $sample"
}

export -f run_bw

BAMS=(
  "corrected_names/bam/DU145_Veh_1.sorted.bam"
  "corrected_names/bam/DU145_Veh_2.sorted.bam"
  "corrected_names/bam/DU145_Veh_3.sorted.bam"
  "corrected_names/bam/DU145_Tegto_1.sorted.bam"
  "corrected_names/bam/DU145_Tegto_2.sorted.bam"
  "corrected_names/bam/DU145_Tegto_3.sorted.bam"
  "corrected_names/bam/DMSOInput_aln.bam"
  "corrected_names/bam/PFInput_aln.bam"
)

for BAM in "${BAMS[@]}"; do
  [[ -f "$BAM" ]] || { echo "Missing BAM: $BAM"; exit 1; }
done

for ((i=0; i<${#BAMS[@]}; i+=2)); do
  run_bw "${BAMS[$i]}" &
  if (( i+1 < ${#BAMS[@]} )); then
    run_bw "${BAMS[$i+1]}" &
  fi
  wait
done

echo "All bamCoverage jobs finished."
