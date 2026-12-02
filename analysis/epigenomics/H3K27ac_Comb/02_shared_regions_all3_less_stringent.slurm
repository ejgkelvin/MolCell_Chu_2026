#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-00:30
#SBATCH -c 2
#SBATCH --mem=6G
#SBATCH --job-name H3K27ac_shared_FDR0.05
#SBATCH -o logs/%j.shared.out
#SBATCH -e logs/%j.shared.err

set -eo pipefail
mkdir -p logs combinatorial

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

sort_bed () {
  local in="$1"
  local out="$2"
  awk 'BEGIN{OFS="\t"} NF>=3 {print $1,$2,$3}' "$in" \
  | LC_ALL=C sort -k1,1 -k2,2n > "$out"
}

# Inputs
MCF7_GAIN=combinatorial/MCF7.GAIN_FDR0.05_signOnly.bed
DU145_GAIN=combinatorial/DU145.GAIN_FDR0.05_signOnly.bed
MB468_GAIN=combinatorial/MB468.GAIN_FDR0.05_signOnly.bed

MCF7_LOSS=combinatorial/MCF7.LOSS_FDR0.05_signOnly.bed
DU145_LOSS=combinatorial/DU145.LOSS_FDR0.05_signOnly.bed
MB468_LOSS=combinatorial/MB468.LOSS_FDR0.05_signOnly.bed

for f in "$MCF7_GAIN" "$DU145_GAIN" "$MB468_GAIN" "$MCF7_LOSS" "$DU145_LOSS" "$MB468_LOSS"; do
  [[ -s "$f" ]] || { echo "[ERROR] Missing: $f" >&2; exit 1; }
done

# Sort
sort_bed "$MCF7_GAIN"  combinatorial/MCF7.GAIN.sorted.bed
sort_bed "$DU145_GAIN" combinatorial/DU145.GAIN.sorted.bed
sort_bed "$MB468_GAIN" combinatorial/MB468.GAIN.sorted.bed

sort_bed "$MCF7_LOSS"  combinatorial/MCF7.LOSS.sorted.bed
sort_bed "$DU145_LOSS" combinatorial/DU145.LOSS.sorted.bed
sort_bed "$MB468_LOSS" combinatorial/MB468.LOSS.sorted.bed

# Shared segments present in ALL 3 (count==3)
bedtools multiinter -i \
  combinatorial/MCF7.GAIN.sorted.bed \
  combinatorial/DU145.GAIN.sorted.bed \
  combinatorial/MB468.GAIN.sorted.bed \
| awk 'BEGIN{OFS="\t"} $4==3 {print $1,$2,$3}' \
> combinatorial/shared_GAIN_all3_FDR0.05_signOnly.bed

bedtools multiinter -i \
  combinatorial/MCF7.LOSS.sorted.bed \
  combinatorial/DU145.LOSS.sorted.bed \
  combinatorial/MB468.LOSS.sorted.bed \
| awk 'BEGIN{OFS="\t"} $4==3 {print $1,$2,$3}' \
> combinatorial/shared_LOSS_all3_FDR0.05_signOnly.bed

# Merge adjacent segments for cleaner “regions”
LC_ALL=C sort -k1,1 -k2,2n combinatorial/shared_GAIN_all3_FDR0.05_signOnly.bed \
| bedtools merge -i - \
> combinatorial/shared_GAIN_all3_FDR0.05_signOnly.merged.bed

LC_ALL=C sort -k1,1 -k2,2n combinatorial/shared_LOSS_all3_FDR0.05_signOnly.bed \
| bedtools merge -i - \
> combinatorial/shared_LOSS_all3_FDR0.05_signOnly.merged.bed

echo "[OK] Shared GAIN raw:    $(wc -l < combinatorial/shared_GAIN_all3_FDR0.05_signOnly.bed)"
echo "[OK] Shared GAIN merged: $(wc -l < combinatorial/shared_GAIN_all3_FDR0.05_signOnly.merged.bed)"
echo "[OK] Shared LOSS raw:    $(wc -l < combinatorial/shared_LOSS_all3_FDR0.05_signOnly.bed)"
echo "[OK] Shared LOSS merged: $(wc -l < combinatorial/shared_LOSS_all3_FDR0.05_signOnly.merged.bed)"
