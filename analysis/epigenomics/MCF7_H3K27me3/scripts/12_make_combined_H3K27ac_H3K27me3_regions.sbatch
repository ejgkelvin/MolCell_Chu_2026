#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -J MCF7_combinedK27
#SBATCH -o logs/MCF7_combinedK27.%j.out
#SBATCH -e logs/MCF7_combinedK27.%j.err

set -euo pipefail

ME3_DIR="/home/cc452/sicinskilab/cc452/MCF7_H3K27me3"
AC_DIR="/home/cc452/sicinskilab/cc452/MCF7_H3K27ac"

cd "${ME3_DIR}"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env
set -u

AC_BED="${AC_DIR}/downstream/union_peaks.bed"
ME3_BED="${ME3_DIR}/downstream/union_peaks.bed"

OUTDIR="${ME3_DIR}/downstream/H3K27ac_H3K27me3_combined"
mkdir -p "${OUTDIR}"

AC3="${OUTDIR}/MCF7_H3K27ac_union_peaks.3col.bed"
ME33="${OUTDIR}/MCF7_H3K27me3_union_peaks.3col.bed"
CAT_BED="${OUTDIR}/MCF7_H3K27ac_H3K27me3_concat_regions.bed"
COMBINED_BED="${OUTDIR}/MCF7_H3K27ac_H3K27me3_combined_regions.bed"

test -s "${AC_BED}"
test -s "${ME3_BED}"

awk 'BEGIN{OFS="\t"} $1 !~ /^#/ {print $1,$2,$3}' "${AC_BED}"  > "${AC3}"
awk 'BEGIN{OFS="\t"} $1 !~ /^#/ {print $1,$2,$3}' "${ME3_BED}" > "${ME33}"

cat "${AC3}" "${ME33}" | LC_ALL=C sort -k1,1 -k2,2n > "${CAT_BED}"
bedtools merge -i "${CAT_BED}" > "${COMBINED_BED}"

echo "Counts:"
echo -n "  H3K27ac union peaks:  "
wc -l < "${AC3}"
echo -n "  H3K27me3 union peaks: "
wc -l < "${ME33}"
echo -n "  Combined merged regions: "
wc -l < "${COMBINED_BED}"
echo

echo "Preview:"
head -5 "${COMBINED_BED}"
echo
echo "Final output:"
echo "  ${COMBINED_BED}"
