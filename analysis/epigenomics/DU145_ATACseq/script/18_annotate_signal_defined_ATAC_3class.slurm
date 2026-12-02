#!/bin/bash
#SBATCH -J DU145_ATAC_3class
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=16G
#SBATCH -t 0-04:00
#SBATCH -o 09_logs/DU145_ATAC_3class.%j.out
#SBATCH -e 09_logs/DU145_ATAC_3class.%j.err

set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

cd "${SLURM_SUBMIT_DIR}"

OUTDIR=13_signal_defined_annotation
rm -rf "${OUTDIR}"
mkdir -p "${OUTDIR}"

UPBED=11_signal_defined_from_mBW/DU145_ATAC_Tegto_signal_defined_UP.bed
DOWNBED=11_signal_defined_from_mBW/DU145_ATAC_Tegto_signal_defined_DOWN.bed
PROMOTER_BED=10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed
GTF=/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf

for f in "${UPBED}" "${DOWNBED}" "${PROMOTER_BED}" "${GTF}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: missing file ${f}" >&2
    exit 1
  fi
done

echo "Using bedtools:"
which bedtools
bedtools --version

# promoter bed
sort -k1,1 -k2,2n "${PROMOTER_BED}" > "${OUTDIR}/promoter.sorted.bed"

# merged gene-body bed from GTF gene entries
awk 'BEGIN{FS=OFS="\t"} $0 !~ /^#/ && $3=="gene" {
  s=$4-1; if (s<0) s=0;
  print $1, s, $5
}' "${GTF}" \
  | sort -k1,1 -k2,2n \
  | bedtools merge -i - \
  > "${OUTDIR}/gene_body_merged.bed"

# intragenic = gene body minus promoter
bedtools subtract \
  -a "${OUTDIR}/gene_body_merged.bed" \
  -b "${OUTDIR}/promoter.sorted.bed" \
  > "${OUTDIR}/intragenic_excl_promoter.bed"

annotate_bed () {
  local INBED=$1
  local GROUP=$2
  local OUTTSV=$3

  sort -k1,1 -k2,2n "${INBED}" | uniq > "${OUTDIR}/${GROUP}.all.sorted.bed"

  bedtools intersect -u \
    -a "${OUTDIR}/${GROUP}.all.sorted.bed" \
    -b "${OUTDIR}/promoter.sorted.bed" \
    > "${OUTDIR}/${GROUP}.promoter_hits.bed"

  bedtools intersect -u \
    -a "${OUTDIR}/${GROUP}.all.sorted.bed" \
    -b "${OUTDIR}/intragenic_excl_promoter.bed" \
    > "${OUTDIR}/${GROUP}.intragenic_hits.bed"

  awk 'BEGIN{FS=OFS="\t"} {print $1,$2,$3,"Promoter"}' \
    "${OUTDIR}/${GROUP}.promoter_hits.bed" \
    | sort -k1,1 -k2,2n \
    > "${OUTDIR}/${GROUP}.promoter.class.tsv"

  awk 'BEGIN{FS=OFS="\t"} {print $1,$2,$3,"Intragenic"}' \
    "${OUTDIR}/${GROUP}.intragenic_hits.bed" \
    | sort -k1,1 -k2,2n \
    > "${OUTDIR}/${GROUP}.intragenic.class.tsv"

  cat "${OUTDIR}/${GROUP}.promoter.class.tsv" "${OUTDIR}/${GROUP}.intragenic.class.tsv" \
    | awk 'BEGIN{FS=OFS="\t"} !seen[$1 FS $2 FS $3]++' \
    | sort -k1,1 -k2,2n \
    > "${OUTDIR}/${GROUP}.non_distal.class.tsv"

  awk 'BEGIN{FS=OFS="\t"}
       FNR==NR {cls[$1 FS $2 FS $3]=$4; next}
       {
         key=$1 FS $2 FS $3;
         if (key in cls) print $1,$2,$3,cls[key];
         else            print $1,$2,$3,"Distal";
       }' \
      "${OUTDIR}/${GROUP}.non_distal.class.tsv" \
      "${OUTDIR}/${GROUP}.all.sorted.bed" \
      > "${OUTTSV}"
}

annotate_bed "${UPBED}"   "UP"   "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_UP.3class.tsv"
annotate_bed "${DOWNBED}" "DOWN" "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_DOWN.3class.tsv"

{
  echo -e "Group\tClass\tCount"
  for grp in UP DOWN; do
    awk -v G="${grp}" 'BEGIN{FS=OFS="\t"} {n[$4]++} END{for(k in n) print G,k,n[k]}' \
      "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_${grp}.3class.tsv"
  done
} > "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_3class_summary.tsv"

echo
echo "Output files:"
ls -lh "${OUTDIR}"

echo
echo "Summary:"
cat "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_3class_summary.tsv"
