#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -J MCF7_commonK27
#SBATCH -o logs/MCF7_commonK27.%j.out
#SBATCH -e logs/MCF7_commonK27.%j.err

set -euo pipefail

# --------------------------------------------------
# Project dirs
# --------------------------------------------------
ME3_DIR="/home/cc452/sicinskilab/cc452/MCF7_H3K27me3"
AC_DIR="/home/cc452/sicinskilab/cc452/MCF7_H3K27ac"

cd "${ME3_DIR}"

# --------------------------------------------------
# Activate bedtools env
# --------------------------------------------------
set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env
set -u

# --------------------------------------------------
# Inputs
# --------------------------------------------------
AC_BED="${AC_DIR}/downstream/union_peaks.bed"
ME3_BED="${ME3_DIR}/downstream/union_peaks.bed"

OUTDIR="${ME3_DIR}/downstream/H3K27ac_H3K27me3_common"
mkdir -p "${OUTDIR}"

AC3="${OUTDIR}/MCF7_H3K27ac_union_peaks.3col.sorted.bed"
ME33="${OUTDIR}/MCF7_H3K27me3_union_peaks.3col.sorted.bed"

RAW_OVERLAP="${OUTDIR}/MCF7_H3K27ac_H3K27me3_raw_overlap_intervals.bed"
COMMON_BED="${OUTDIR}/MCF7_H3K27ac_H3K27me3_common_regions.bed"

# --------------------------------------------------
# Checks
# --------------------------------------------------
test -s "${AC_BED}"
test -s "${ME3_BED}"

echo "H3K27ac BED:  ${AC_BED}"
echo "H3K27me3 BED: ${ME3_BED}"
echo

# --------------------------------------------------
# Keep only first 3 BED columns and sort
# --------------------------------------------------
awk 'BEGIN{OFS="\t"} $1 !~ /^#/ {print $1,$2,$3}' "${AC_BED}"  | LC_ALL=C sort -k1,1 -k2,2n > "${AC3}"
awk 'BEGIN{OFS="\t"} $1 !~ /^#/ {print $1,$2,$3}' "${ME3_BED}" | LC_ALL=C sort -k1,1 -k2,2n > "${ME33}"

echo "Peak counts:"
echo -n "  H3K27ac union peaks:  "
wc -l < "${AC3}"
echo -n "  H3K27me3 union peaks: "
wc -l < "${ME33}"
echo

# --------------------------------------------------
# Build actual overlap intervals:
# for each overlapping pair, take
#   start = max(ac_start, me3_start)
#   end   = min(ac_end,   me3_end)
# then merge redundant overlaps
# --------------------------------------------------
bedtools intersect -a "${AC3}" -b "${ME33}" -wa -wb | \
awk 'BEGIN{OFS="\t"}{
  s = ($2 > $5 ? $2 : $5);
  e = ($3 < $6 ? $3 : $6);
  if (e > s) print $1, s, e;
}' | \
LC_ALL=C sort -k1,1 -k2,2n > "${RAW_OVERLAP}"

bedtools merge -i "${RAW_OVERLAP}" > "${COMMON_BED}"

echo "Common-region counts:"
echo -n "  Raw overlap intervals: "
wc -l < "${RAW_OVERLAP}"
echo -n "  Nonredundant common regions: "
wc -l < "${COMMON_BED}"
echo

echo "Preview of final common BED:"
head -5 "${COMMON_BED}"
echo

echo "Final output:"
echo "  ${COMMON_BED}"
