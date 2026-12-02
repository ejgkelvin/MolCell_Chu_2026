#!/bin/bash
set -eo pipefail

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
BEDTOOLS_ENV="/home/cc452/.conda/envs/bedtools_env"

WORKDIR="/home/cc452/sicinskilab/cc452/MB468_H3K27ac"
cd "${WORKDIR}"

mkdir -p 10_gene_level_volcano

source "${CONDA_BASE}/etc/profile.d/conda.sh"
set +u
conda activate "${BEDTOOLS_ENV}"
set -u

GTF="/home/cc452/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
SIGTAB="09_scatter_inputs/chipSignals_MB468_H3K27ac_unionPeaks_500bp_CPM.tab"

PROMBED="10_gene_level_volcano/gencode_v32_gene_promoters_2kb.bed"
PROMBED_SORTED="10_gene_level_volcano/gencode_v32_gene_promoters_2kb.bed.sorted"

WINBED="10_gene_level_volcano/MB468_H3K27ac_500bp_windows.bed"
WINBED_SORTED="10_gene_level_volcano/MB468_H3K27ac_500bp_windows.bed.sorted"

MAP_TSV="10_gene_level_volcano/MB468_H3K27ac_500bp_windows_x_promoters.tsv"
VALID_CHROMS="10_gene_level_volcano/MB468_valid_chroms.txt"

[[ -s "${GTF}" ]] || { echo "[ERROR] Missing GTF: ${GTF}" >&2; exit 1; }
[[ -s "${SIGTAB}" ]] || { echo "[ERROR] Missing signal table: ${SIGTAB}" >&2; exit 1; }

# --------------------------------------------------
# Build 500-bp windows BED from signal table
# Robust to header like #'chr' 'start' 'end'
# --------------------------------------------------
awk 'BEGIN{FS=OFS="\t"}
NR==1{
  for(i=1;i<=NF;i++){
    key=$i
    gsub(/^#/,"",key)
    gsub(/["'\'']/,"",key)
    gsub(/^[[:space:]]+|[[:space:]]+$/,"",key)
    if(key=="chr") cchr=i
    else if(key=="start") cstart=i
    else if(key=="end") cend=i
  }
  if(cchr==0 || cstart==0 || cend==0){
    print "[ERROR] Failed to find chr/start/end columns in header" > "/dev/stderr"
    for(i=1;i<=NF;i++) print "[HEADER]", i, $i > "/dev/stderr"
    exit 1
  }
  next
}
{
  chr=$cchr
  s=$cstart
  e=$cend
  gsub(/["'\'']/,"",chr)
  gsub(/^[[:space:]]+|[[:space:]]+$/,"",chr)
  gsub(/^[[:space:]]+|[[:space:]]+$/,"",s)
  gsub(/^[[:space:]]+|[[:space:]]+$/,"",e)

  if(chr != "" && s ~ /^[0-9]+$/ && e ~ /^[0-9]+$/){
    rid = chr ":" s ":" e
    print chr, s, e, rid
  }
}' "${SIGTAB}" > "${WINBED}"

LC_ALL=C sort -k1,1 -k2,2n "${WINBED}" > "${WINBED_SORTED}"

cut -f1 "${WINBED_SORTED}" | LC_ALL=C sort -u > "${VALID_CHROMS}"

echo "[INFO] n_windows_total = $(wc -l < "${WINBED_SORTED}")"

# --------------------------------------------------
# Build promoter BED from gene-level TSS ±2 kb
# Keep only chromosomes present in MB468 windows
# --------------------------------------------------
awk 'BEGIN{FS=OFS="\t"}
FNR==NR { keep[$1]=1; next }
$0 !~ /^#/ && $3=="gene" {
  chr=$1; start=$4-1; end=$5; strand=$7; attr=$9;
  if(!(chr in keep)) next

  gene_id=""; gene_name="";
  n=split(attr,a,";");
  for(i=1;i<=n;i++){
    gsub(/^[ \t]+|[ \t]+$/,"",a[i]);
    if(a[i] ~ /^gene_id /){
      gene_id=a[i]; sub(/^gene_id "/,"",gene_id); sub(/"$/,"",gene_id)
    }
    if(a[i] ~ /^gene_name /){
      gene_name=a[i]; sub(/^gene_name "/,"",gene_name); sub(/"$/,"",gene_name)
    }
  }

  if(gene_id=="") next
  if(gene_name=="") gene_name=gene_id
  if(start < 0) start = 0

  tss = (strand=="+") ? start : end-1
  s = tss - 2000
  e = tss + 2000
  if(s < 0) s = 0

  print chr, s, e, gene_id, gene_name, strand
}' "${VALID_CHROMS}" "${GTF}" > "${PROMBED}"

LC_ALL=C sort -k1,1 -k2,2n "${PROMBED}" > "${PROMBED_SORTED}"

echo "[INFO] n_promoters_total = $(wc -l < "${PROMBED_SORTED}")"

# --------------------------------------------------
# Intersect windows with promoters
# --------------------------------------------------
bedtools intersect -wa -wb \
  -a "${WINBED_SORTED}" \
  -b "${PROMBED_SORTED}" \
  > "${MAP_TSV}"

echo "[INFO] n_window_x_promoter = $(wc -l < "${MAP_TSV}")"

echo "[OK] Wrote:"
echo "  ${PROMBED}"
echo "  ${PROMBED_SORTED}"
echo "  ${WINBED}"
echo "  ${WINBED_SORTED}"
echo "  ${MAP_TSV}"
