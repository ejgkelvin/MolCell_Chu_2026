#!/bin/bash
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=12G
#SBATCH -t 04:00:00
#SBATCH -J DU145_pSTAT1_count
#SBATCH -o logs/DU145_pSTAT1_count_%j.out
#SBATCH -e logs/DU145_pSTAT1_count_%j.err

set -euo pipefail

mkdir -p logs counts_corrected

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

command -v bedtools >/dev/null 2>&1 || { echo "ERROR: bedtools not found in current env"; exit 1; }

BED="union_peaks_corrected/DU145_pSTAT1_corrected.union_summit250bp_merged.named.bed"

BAMS=(
  "corrected_names/bam/DU145_Veh_1.sorted.bam"
  "corrected_names/bam/DU145_Veh_2.sorted.bam"
  "corrected_names/bam/DU145_Veh_3.sorted.bam"
  "corrected_names/bam/DU145_Tegto_1.sorted.bam"
  "corrected_names/bam/DU145_Tegto_2.sorted.bam"
  "corrected_names/bam/DU145_Tegto_3.sorted.bam"
)

[[ -f "$BED" ]] || { echo "Missing BED: $BED"; exit 1; }
for bam in "${BAMS[@]}"; do
  [[ -f "$bam" ]] || { echo "Missing BAM: $bam"; exit 1; }
done

bedtools multicov \
  -bams "${BAMS[@]}" \
  -bed "$BED" \
  > counts_corrected/DU145_pSTAT1_corrected.unionPeakCounts.raw.tsv

{
  echo -e "chr\tstart\tend\tpeak_id\tVeh_1\tVeh_2\tVeh_3\tTegto_1\tTegto_2\tTegto_3"
  cat counts_corrected/DU145_pSTAT1_corrected.unionPeakCounts.raw.tsv
} > counts_corrected/DU145_pSTAT1_corrected.unionPeakCounts.tsv

echo "Counting finished."
