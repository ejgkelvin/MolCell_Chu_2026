#!/bin/bash
#SBATCH -J HCC1806_ATAC_alink
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=16G
#SBATCH -t 0-04:00
#SBATCH -o 09_logs/HCC1806_ATAC_alink.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_alink.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

mkdir -p 17_gene_level_allATAC
mkdir -p 17_gene_level_allATAC/tmp

set +u
source ~/.bashrc
conda activate bedtools_env
set -u

MBW=08_multiBW_peaks/HCC1806_ATAC_unionPeaks_CPM.mBW.tab
PROM=10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed
TSS=10_anno/hg38.v32.TSS.transcripts.1bp.canon.bed
GTF=~/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf

awk 'BEGIN{FS=OFS="\t"}
NR==1 {next}
{
  gsub(/^#/, "", $1)
  gsub(/["'\'']/, "", $1)
  peak_id=$1"_"$2"_"$3
  print $1,$2,$3,peak_id
}' "$MBW" \
| LC_ALL=C sort -k1,1 -k2,2n \
> 17_gene_level_allATAC/tmp/union_peaks.bed

awk -F '\t' 'BEGIN{OFS="\t"}
$0 !~ /^#/ && $3=="gene" {
  chr=$1; start=$4-1; end=$5; strand=$7; attrs=$9
  gene_id=""; gene_name=""
  if (match(attrs, /gene_id "([^"]+)"/, a)) gene_id=a[1]
  if (match(attrs, /gene_name "([^"]+)"/, b)) gene_name=b[1]
  if (start < 0) start = 0
  if (gene_id != "") print chr, start, end, gene_id, gene_name, strand
}' "$GTF" \
| LC_ALL=C sort -k1,1 -k2,2n \
> 17_gene_level_allATAC/tmp/gene_body.bed

LC_ALL=C sort -k1,1 -k2,2n "$PROM" > 17_gene_level_allATAC/tmp/promoter.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n "$TSS"  > 17_gene_level_allATAC/tmp/TSS.sorted.bed

# promoter overlap: peak bed (4 cols) + promoter bed (7 cols)
# promoter bed columns:
# 5 chr, 6 start, 7 end, 8 transcript_id, 9 gene_id, 10 gene_name, 11 strand
bedtools intersect -wa -wb \
  -a 17_gene_level_allATAC/tmp/union_peaks.bed \
  -b 17_gene_level_allATAC/tmp/promoter.sorted.bed \
| awk 'BEGIN{OFS="\t"} {print $4,$9,$10,"Promoter"}' \
| sort -u \
> 17_gene_level_allATAC/tmp/promoter_assignments.tsv

bedtools intersect -v \
  -a 17_gene_level_allATAC/tmp/union_peaks.bed \
  -b 17_gene_level_allATAC/tmp/promoter.sorted.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 17_gene_level_allATAC/tmp/nonpromoter_peaks.bed

# intragenic: peak bed (4 cols) + gene body bed (6 cols)
# gene body columns:
# 5 chr, 6 start, 7 end, 8 gene_id, 9 gene_name, 10 strand
bedtools intersect -wa -wb \
  -a 17_gene_level_allATAC/tmp/nonpromoter_peaks.bed \
  -b 17_gene_level_allATAC/tmp/gene_body.bed \
| awk 'BEGIN{OFS="\t"} {print $4,$8,$9,"Intragenic"}' \
| sort -u \
> 17_gene_level_allATAC/tmp/intragenic_assignments.tsv

cut -f1 17_gene_level_allATAC/tmp/intragenic_assignments.tsv | sort -u \
> 17_gene_level_allATAC/tmp/intragenic_peak_ids.txt

awk 'BEGIN{FS=OFS="\t"}
NR==FNR {seen[$1]=1; next}
!($4 in seen) {print}
' 17_gene_level_allATAC/tmp/intragenic_peak_ids.txt \
   17_gene_level_allATAC/tmp/nonpromoter_peaks.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 17_gene_level_allATAC/tmp/distal_peaks.bed

# distal closest: peak bed (4 cols) + TSS bed (7 cols) + distance
# TSS bed columns:
# 5 chr, 6 start, 7 end, 8 transcript_id, 9 gene_id, 10 gene_name, 11 strand, 12 distance
bedtools closest -d \
  -a 17_gene_level_allATAC/tmp/distal_peaks.bed \
  -b 17_gene_level_allATAC/tmp/TSS.sorted.bed \
| awk 'BEGIN{OFS="\t"} {print $4,$9,$10,"Distal"}' \
| sort -u \
> 17_gene_level_allATAC/tmp/distal_assignments.tsv

{
  cat 17_gene_level_allATAC/tmp/promoter_assignments.tsv
  cat 17_gene_level_allATAC/tmp/intragenic_assignments.tsv
  cat 17_gene_level_allATAC/tmp/distal_assignments.tsv
} | sort -u \
> 17_gene_level_allATAC/HCC1806_allATAC_peak_to_gene_assignments.tsv

echo "Done:"
echo "  17_gene_level_allATAC/HCC1806_allATAC_peak_to_gene_assignments.tsv"
echo
echo "Counts by assignment class:"
awk 'BEGIN{OFS="\t"} {c[$4]++} END{for (k in c) print k,c[k]}' \
  17_gene_level_allATAC/HCC1806_allATAC_peak_to_gene_assignments.tsv | sort
