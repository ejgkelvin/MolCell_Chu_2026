#!/bin/bash
#SBATCH -J MB468_3class
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=12000
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
BEDTOOLS_ENV="/home/cc452/.conda/envs/bedtools_env"

WORKDIR="/home/cc452/sicinskilab/cc452/MB468_H3K27ac"
cd "${WORKDIR}"

mkdir -p logs 09_annotation_3class

source "${CONDA_BASE}/etc/profile.d/conda.sh"
set +u
conda activate "${BEDTOOLS_ENV}"
set -u

GTF="/home/cc452/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"

UPBED="08_signal_defined_regions/MB468_H3K27ac_signalUP_rawP0.05_500bp.bed"
DOWNBED="08_signal_defined_regions/MB468_H3K27ac_signalDOWN_rawP0.05_500bp.bed"

OUTDIR="09_annotation_3class"
TSS_BED="${OUTDIR}/gencode_v32_TSS_2kb_merged.bed"
GENEBODY_BED="${OUTDIR}/gencode_v32_genebody_merged.bed"
INTRAGENIC_BED="${OUTDIR}/gencode_v32_intragenic_excluding_promoter.bed"

for f in "${GTF}" "${UPBED}" "${DOWNBED}"; do
  [[ -s "${f}" ]] || { echo "[ERROR] Missing file: ${f}" >&2; exit 1; }
done

echo "[INFO] Building promoter and gene-body annotation beds"

awk 'BEGIN{FS=OFS="\t"}
  $0 !~ /^#/ && $3=="gene" {
    chr=$1; start=$4-1; end=$5; strand=$7;
    if (start < 0) start = 0;
    tss = (strand=="+") ? start : end-1;
    pstart = tss - 2000;
    pend   = tss + 2000;
    if (pstart < 0) pstart = 0;
    print chr, pstart, pend
  }' "${GTF}" \
| awk '$1 ~ /^chr/' \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - \
> "${TSS_BED}"

awk 'BEGIN{FS=OFS="\t"}
  $0 !~ /^#/ && $3=="gene" {
    chr=$1; start=$4-1; end=$5;
    if (start < 0) start = 0;
    print chr, start, end
  }' "${GTF}" \
| awk '$1 ~ /^chr/' \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - \
> "${GENEBODY_BED}"

bedtools subtract -a "${GENEBODY_BED}" -b "${TSS_BED}" > "${INTRAGENIC_BED}"

echo "[INFO] promoter regions:   $(wc -l < "${TSS_BED}")"
echo "[INFO] gene-body regions:  $(wc -l < "${GENEBODY_BED}")"
echo "[INFO] intragenic regions: $(wc -l < "${INTRAGENIC_BED}")"

annotate_one () {
  local INBED="$1"
  local PREFIX="$2"

  local TMP_PROM="${OUTDIR}/${PREFIX}.promoter.tmp.bed"
  local TMP_INTRA="${OUTDIR}/${PREFIX}.intragenic.tmp.bed"
  local TMP_DIST="${OUTDIR}/${PREFIX}.distal.tmp.bed"

  local OUT_ANN="${OUTDIR}/${PREFIX}.annotated.tsv"
  local OUT_SUM="${OUTDIR}/${PREFIX}.summary.tsv"

  bedtools intersect -u -a "${INBED}" -b "${TSS_BED}" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${TMP_PROM}"

  bedtools intersect -u -a "${INBED}" -b "${INTRAGENIC_BED}" \
    | bedtools intersect -v -a - -b "${TSS_BED}" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${TMP_INTRA}"

  cat "${TMP_PROM}" "${TMP_INTRA}" \
    | LC_ALL=C sort -k1,1 -k2,2n \
    > "${OUTDIR}/${PREFIX}.non_distal.tmp.bed"

  bedtools intersect -v -a "${INBED}" -b "${OUTDIR}/${PREFIX}.non_distal.tmp.bed" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${TMP_DIST}"

  {
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,"Promoter"}'   "${TMP_PROM}"
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,"Intragenic"}' "${TMP_INTRA}"
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,"Distal"}'     "${TMP_DIST}"
  } | LC_ALL=C sort -k1,1 -k2,2n > "${OUT_ANN}"

  awk 'BEGIN{FS=OFS="\t"}
    {count[$7]++}
    END{
      cats[1]="Promoter"; cats[2]="Intragenic"; cats[3]="Distal";
      total=0;
      for(i=1;i<=3;i++) total += count[cats[i]];
      print "Class","Count","Percent";
      for(i=1;i<=3;i++){
        c = count[cats[i]] + 0;
        p = (total>0 ? 100*c/total : 0);
        printf "%s\t%d\t%.1f\n", cats[i], c, p;
      }
    }' "${OUT_ANN}" > "${OUT_SUM}"

  rm -f "${TMP_PROM}" "${TMP_INTRA}" "${TMP_DIST}" "${OUTDIR}/${PREFIX}.non_distal.tmp.bed"
}

annotate_one "${UPBED}"   "MB468_signalUP_rawP0.05_500bp"
annotate_one "${DOWNBED}" "MB468_signalDOWN_rawP0.05_500bp"

echo "[OK] Wrote:"
echo "  ${OUTDIR}/MB468_signalUP_rawP0.05_500bp.annotated.tsv"
echo "  ${OUTDIR}/MB468_signalUP_rawP0.05_500bp.summary.tsv"
echo "  ${OUTDIR}/MB468_signalDOWN_rawP0.05_500bp.annotated.tsv"
echo "  ${OUTDIR}/MB468_signalDOWN_rawP0.05_500bp.summary.tsv"
