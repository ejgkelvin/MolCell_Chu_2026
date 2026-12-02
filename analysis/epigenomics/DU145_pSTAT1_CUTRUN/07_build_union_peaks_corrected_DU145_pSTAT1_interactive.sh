#!/bin/bash
set -euo pipefail

mkdir -p logs union_peaks_corrected

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

command -v bedtools >/dev/null 2>&1 || { echo "ERROR: bedtools not found in current env"; exit 1; }

SUMMITS=(
  "macs2_corrected/DU145_Veh_1/DU145_Veh_1_summits.bed"
  "macs2_corrected/DU145_Veh_2/DU145_Veh_2_summits.bed"
  "macs2_corrected/DU145_Veh_3/DU145_Veh_3_summits.bed"
  "macs2_corrected/DU145_Tegto_1/DU145_Tegto_1_summits.bed"
  "macs2_corrected/DU145_Tegto_2/DU145_Tegto_2_summits.bed"
  "macs2_corrected/DU145_Tegto_3/DU145_Tegto_3_summits.bed"
)

for f in "${SUMMITS[@]}"; do
  [[ -f "$f" ]] || { echo "Missing summit file: $f"; exit 1; }
done

cat "${SUMMITS[@]}" > union_peaks_corrected/all_samples.summits.raw.bed

awk 'BEGIN{OFS="\t"}
{
  chr=$1
  start=$2-250
  end=$2+250
  if (start < 0) start=0
  print chr, start, end
}' union_peaks_corrected/all_samples.summits.raw.bed \
| sort -k1,1 -k2,2n \
| bedtools merge -i - \
> union_peaks_corrected/DU145_pSTAT1_corrected.union_summit250bp_merged.bed

awk 'BEGIN{OFS="\t"} {print $1,$2,$3,"peak_"NR}' \
  union_peaks_corrected/DU145_pSTAT1_corrected.union_summit250bp_merged.bed \
> union_peaks_corrected/DU145_pSTAT1_corrected.union_summit250bp_merged.named.bed

wc -l union_peaks_corrected/all_samples.summits.raw.bed \
     union_peaks_corrected/DU145_pSTAT1_corrected.union_summit250bp_merged.bed \
> union_peaks_corrected/DU145_pSTAT1_corrected.union_peak_counts.txt

echo "Union peak construction finished."
