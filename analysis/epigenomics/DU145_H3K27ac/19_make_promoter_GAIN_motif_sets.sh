#!/bin/bash
set -euo pipefail

cd /home/cc452/sicinskilab/cc452/DU145_H3K27ac

OUTDIR="12_motif_promoter_GAIN"
mkdir -p "${OUTDIR}"

GTF="/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"

GAIN_BED_IN="08_peak_annotation_signal/GAIN_signal.bed"
ALL_WINDOWS_BED_IN="10_gene_level_volcano/DU145_H3K27ac_500bp_windows.bed"

PROMOTER_BED="${OUTDIR}/gencode_v32_promoters_2kb_merged.bed"
ALL_PROM_BED="${OUTDIR}/all_promoter_windows.bed"
FG_BED="${OUTDIR}/DU145_H3K27ac_GAIN_promoter.bed"
BG_BED="${OUTDIR}/DU145_H3K27ac_nonGAIN_promoter_background.bed"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

# -----------------------------
# Build merged promoter BED from GTF
# promoter = TSS +/- 2 kb
# -----------------------------
awk 'BEGIN{FS=OFS="\t"}
$0 !~ /^#/ && $3=="gene" {
  chr=$1; start=$4; end=$5; strand=$7;
  if (strand=="+") {
    pstart=start-2000; if (pstart<1) pstart=1;
    pend=start+2000;
  } else if (strand=="-") {
    pstart=end-2000; if (pstart<1) pstart=1;
    pend=end+2000;
  } else next;
  print chr, pstart-1, pend
}' "${GTF}" \
| LC_ALL=C sort -k1,1 -k2,2n -k3,3n \
| bedtools merge -i - \
> "${PROMOTER_BED}"

# -----------------------------
# Foreground: gained windows that overlap promoters
# -----------------------------
bedtools intersect \
  -a "${GAIN_BED_IN}" \
  -b "${PROMOTER_BED}" \
  -u \
| LC_ALL=C sort -k1,1 -k2,2n -k3,3n | uniq \
> "${FG_BED}"

# -----------------------------
# All promoter-overlapping windows from the full 500-bp universe
# -----------------------------
bedtools intersect \
  -a "${ALL_WINDOWS_BED_IN}" \
  -b "${PROMOTER_BED}" \
  -u \
| LC_ALL=C sort -k1,1 -k2,2n -k3,3n | uniq \
> "${ALL_PROM_BED}"

# -----------------------------
# Background = all promoter windows minus gained promoter windows
# -----------------------------
awk 'BEGIN{FS=OFS="\t"}
     NR==FNR { seen[$1 FS $2 FS $3]=1; next }
     !(($1 FS $2 FS $3) in seen) { print $1,$2,$3 }' \
    "${FG_BED}" "${ALL_PROM_BED}" \
> "${BG_BED}"

echo "Foreground promoter gain windows:"
wc -l "${FG_BED}"

echo "Background promoter non-gain windows:"
wc -l "${BG_BED}"

echo "Wrote:"
echo "  ${PROMOTER_BED}"
echo "  ${FG_BED}"
echo "  ${BG_BED}"
