#!/bin/bash
#SBATCH -J HCC1806_ATAC_3cls
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=16G
#SBATCH -t 0-04:00
#SBATCH -o 09_logs/HCC1806_ATAC_3cls.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_3cls.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

mkdir -p 13_signal_defined_annotation
mkdir -p 13_signal_defined_annotation/tmp

set +u
source ~/.bashrc
conda activate bedtools_env
set -u

GTF=~/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf

# ----------------------------
# Build gene-body BED
# ----------------------------
awk -F '\t' 'BEGIN{OFS="\t"}
$0 !~ /^#/ && $3=="gene" {
  chr=$1
  start=$4-1
  end=$5
  strand=$7
  attrs=$9

  gene_id=""
  gene_name=""

  if (match(attrs, /gene_id "([^"]+)"/, a)) gene_id=a[1]
  if (match(attrs, /gene_name "([^"]+)"/, b)) gene_name=b[1]

  if (start < 0) start=0
  if (gene_id != "")
    print chr, start, end, gene_id, gene_name, strand
}' "$GTF" \
| LC_ALL=C sort -k1,1 -k2,2n \
> 13_signal_defined_annotation/tmp/hg38.v32.genes.bed

# ----------------------------
# Input BEDs
# ----------------------------
UPBED=11_signal_defined_from_mBW/HCC1806_ATAC_Tegto_signal_defined_UP.bed
DOWNBED=11_signal_defined_from_mBW/HCC1806_ATAC_Tegto_signal_defined_DOWN.bed
PROM=10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed
GENE=13_signal_defined_annotation/tmp/hg38.v32.genes.bed

# Sort inputs
LC_ALL=C sort -k1,1 -k2,2n "$UPBED"   > 13_signal_defined_annotation/tmp/UP.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n "$DOWNBED" > 13_signal_defined_annotation/tmp/DOWN.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n "$PROM"    > 13_signal_defined_annotation/tmp/promoter.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n "$GENE"    > 13_signal_defined_annotation/tmp/genes.sorted.bed

annotate_one () {
  local inbed="$1"
  local label="$2"

  bedtools intersect -u \
    -a "$inbed" \
    -b 13_signal_defined_annotation/tmp/promoter.sorted.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > "13_signal_defined_annotation/tmp/${label}.promoter.bed"

  bedtools intersect -v \
    -a "$inbed" \
    -b "13_signal_defined_annotation/tmp/${label}.promoter.bed" \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > "13_signal_defined_annotation/tmp/${label}.nonpromoter.bed"

  bedtools intersect -u \
    -a "13_signal_defined_annotation/tmp/${label}.nonpromoter.bed" \
    -b 13_signal_defined_annotation/tmp/genes.sorted.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > "13_signal_defined_annotation/tmp/${label}.intragenic.bed"

  bedtools intersect -v \
    -a "13_signal_defined_annotation/tmp/${label}.nonpromoter.bed" \
    -b "13_signal_defined_annotation/tmp/${label}.intragenic.bed" \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > "13_signal_defined_annotation/tmp/${label}.distal.bed"

  {
    awk -v OFS="\t" -v grp="$label" -v cls="Promoter"   '{print $1,$2,$3,grp,cls}' "13_signal_defined_annotation/tmp/${label}.promoter.bed"
    awk -v OFS="\t" -v grp="$label" -v cls="Intragenic" '{print $1,$2,$3,grp,cls}' "13_signal_defined_annotation/tmp/${label}.intragenic.bed"
    awk -v OFS="\t" -v grp="$label" -v cls="Distal"     '{print $1,$2,$3,grp,cls}' "13_signal_defined_annotation/tmp/${label}.distal.bed"
  } | LC_ALL=C sort -k1,1 -k2,2n \
    > "13_signal_defined_annotation/HCC1806_ATAC_Tegto_signal_defined_${label}_3class.bed"
}

annotate_one "13_signal_defined_annotation/tmp/UP.sorted.bed" "UP"
annotate_one "13_signal_defined_annotation/tmp/DOWN.sorted.bed" "DOWN"

{
  printf "Group\tClass\tCount\n"
  awk 'BEGIN{OFS="\t"} {c[$5]++} END{for (k in c) print "UP",k,c[k]}'   13_signal_defined_annotation/HCC1806_ATAC_Tegto_signal_defined_UP_3class.bed   | sort -k1,1 -k2,2
  awk 'BEGIN{OFS="\t"} {c[$5]++} END{for (k in c) print "DOWN",k,c[k]}' 13_signal_defined_annotation/HCC1806_ATAC_Tegto_signal_defined_DOWN_3class.bed | sort -k1,1 -k2,2
} > 13_signal_defined_annotation/HCC1806_ATAC_Tegto_signal_defined_3class_summary.tsv

echo "Done:"
echo "  13_signal_defined_annotation/HCC1806_ATAC_Tegto_signal_defined_UP_3class.bed"
echo "  13_signal_defined_annotation/HCC1806_ATAC_Tegto_signal_defined_DOWN_3class.bed"
echo "  13_signal_defined_annotation/HCC1806_ATAC_Tegto_signal_defined_3class_summary.tsv"

cat 13_signal_defined_annotation/HCC1806_ATAC_Tegto_signal_defined_3class_summary.tsv
