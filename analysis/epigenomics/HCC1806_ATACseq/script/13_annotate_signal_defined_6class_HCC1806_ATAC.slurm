#!/bin/bash
#SBATCH -J HCC1806_ATAC_6cls
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=24G
#SBATCH -t 0-08:00
#SBATCH -o 09_logs/HCC1806_ATAC_6cls.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_6cls.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

mkdir -p 14_signal_defined_annotation_fine
mkdir -p 14_signal_defined_annotation_fine/tmp

set +u
source ~/.bashrc
conda activate bedtools_env
set -u

GTF=~/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf

# --------------------------------------------------
# Build feature BEDs from GTF
# --------------------------------------------------

awk -F '\t' 'BEGIN{OFS="\t"}
$0 !~ /^#/ && $3=="transcript" {
  chr=$1; start=$4; end=$5; strand=$7; attrs=$9
  transcript_id=""; gene_id=""; gene_name=""
  if (match(attrs, /transcript_id "([^"]+)"/, a)) transcript_id=a[1]
  if (match(attrs, /gene_id "([^"]+)"/, b)) gene_id=b[1]
  if (match(attrs, /gene_name "([^"]+)"/, c)) gene_name=c[1]
  if (transcript_id != "" && gene_id != "") {
    if (strand == "+") {
      tss0 = start - 1
      tss1 = start
    } else if (strand == "-") {
      tss0 = end - 1
      tss1 = end
    } else next
    if (tss0 < 0) tss0 = 0
    pstart = tss0 - 2000
    pend   = tss1 + 2000
    if (pstart < 0) pstart = 0
    print chr, pstart, pend, transcript_id, gene_id, gene_name, strand
  }
}' "$GTF" \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/promoter.bed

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
> 14_signal_defined_annotation_fine/tmp/gene_body.bed

awk -F '\t' 'BEGIN{OFS="\t"}
$0 !~ /^#/ && $3=="exon" {
  chr=$1; start=$4-1; end=$5; strand=$7; attrs=$9
  transcript_id=""; gene_id=""; gene_name=""
  if (match(attrs, /transcript_id "([^"]+)"/, a)) transcript_id=a[1]
  if (match(attrs, /gene_id "([^"]+)"/, b)) gene_id=b[1]
  if (match(attrs, /gene_name "([^"]+)"/, c)) gene_name=c[1]
  if (start < 0) start = 0
  if (transcript_id != "" && gene_id != "")
    print chr, start, end, transcript_id, gene_id, gene_name, strand
}' "$GTF" \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/exons.all.bed

awk -F '\t' 'BEGIN{OFS="\t"}
$0 !~ /^#/ && $3=="transcript" {
  chr=$1; strand=$7; attrs=$9
  transcript_id=""; gene_id=""; gene_name=""
  if (match(attrs, /transcript_id "([^"]+)"/, a)) transcript_id=a[1]
  if (match(attrs, /gene_id "([^"]+)"/, b)) gene_id=b[1]
  if (match(attrs, /gene_name "([^"]+)"/, c)) gene_name=c[1]
  tx_chr[transcript_id]=chr
  tx_strand[transcript_id]=strand
  tx_gene[transcript_id]=gene_id
  tx_gname[transcript_id]=gene_name
}
$0 !~ /^#/ && $3=="exon" {
  chr=$1; start=$4-1; end=$5; strand=$7; attrs=$9
  transcript_id=""
  if (match(attrs, /transcript_id "([^"]+)"/, a)) transcript_id=a[1]
  if (transcript_id != "") {
    n[transcript_id]++
    exon_start[transcript_id, n[transcript_id]] = start
    exon_end[transcript_id, n[transcript_id]]   = end
  }
}
END{
  for (tx in n) {
    ne = n[tx]
    strand = tx_strand[tx]
    chr = tx_chr[tx]
    gid = tx_gene[tx]
    gname = tx_gname[tx]

    idx = 0
    if (strand == "+") idx = 1
    else if (strand == "-") idx = ne
    else continue

    s = exon_start[tx, idx]
    e = exon_end[tx, idx]
    if (s != "" && e != "")
      print chr, s, e, tx, gid, gname, strand
  }
}' "$GTF" \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/first_exon.bed

bedtools subtract \
  -a 14_signal_defined_annotation_fine/tmp/gene_body.bed \
  -b 14_signal_defined_annotation_fine/tmp/exons.all.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/introns.all.bed

bedtools subtract \
  -a 14_signal_defined_annotation_fine/tmp/first_exon.bed \
  -b 14_signal_defined_annotation_fine/tmp/promoter.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/first_exon_nonpromoter.bed

bedtools subtract \
  -a 14_signal_defined_annotation_fine/tmp/introns.all.bed \
  -b 14_signal_defined_annotation_fine/tmp/promoter.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/introns_nonpromoter.bed

awk 'BEGIN{OFS="\t"}
{
  mid = int(($2 + $3) / 2)
  s = mid - 2000
  e = mid + 2000
  if (s < 0) s = 0
  print $1, s, e, $4, $5, $6, $7
}' 14_signal_defined_annotation_fine/tmp/first_exon_nonpromoter.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/promoter_proximal_intragenic_proxy.bed

# other exon = all exons minus promoter minus first exon
bedtools subtract \
  -a 14_signal_defined_annotation_fine/tmp/exons.all.bed \
  -b 14_signal_defined_annotation_fine/tmp/promoter.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/exons_nonpromoter.bed

bedtools subtract \
  -a 14_signal_defined_annotation_fine/tmp/exons_nonpromoter.bed \
  -b 14_signal_defined_annotation_fine/tmp/first_exon_nonpromoter.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/other_exon.bed

# deep intron = introns minus promoter-proximal intragenic proxy
bedtools subtract \
  -a 14_signal_defined_annotation_fine/tmp/introns_nonpromoter.bed \
  -b 14_signal_defined_annotation_fine/tmp/promoter_proximal_intragenic_proxy.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 14_signal_defined_annotation_fine/tmp/deep_intron.bed

UPBED=11_signal_defined_from_mBW/HCC1806_ATAC_Tegto_signal_defined_UP.bed
DOWNBED=11_signal_defined_from_mBW/HCC1806_ATAC_Tegto_signal_defined_DOWN.bed

LC_ALL=C sort -k1,1 -k2,2n "$UPBED"   > 14_signal_defined_annotation_fine/tmp/UP.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n "$DOWNBED" > 14_signal_defined_annotation_fine/tmp/DOWN.sorted.bed

annotate_fine () {
  local inbed="$1"
  local label="$2"

  cp "$inbed" 14_signal_defined_annotation_fine/tmp/${label}.remaining.bed

  bedtools intersect -u \
    -a 14_signal_defined_annotation_fine/tmp/${label}.remaining.bed \
    -b 14_signal_defined_annotation_fine/tmp/promoter.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.Promoter.bed

  bedtools intersect -v \
    -a 14_signal_defined_annotation_fine/tmp/${label}.remaining.bed \
    -b 14_signal_defined_annotation_fine/tmp/${label}.Promoter.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.afterPromoter.bed

  bedtools intersect -u \
    -a 14_signal_defined_annotation_fine/tmp/${label}.afterPromoter.bed \
    -b 14_signal_defined_annotation_fine/tmp/promoter_proximal_intragenic_proxy.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.Promoter_proximal_intragenic.bed

  bedtools intersect -v \
    -a 14_signal_defined_annotation_fine/tmp/${label}.afterPromoter.bed \
    -b 14_signal_defined_annotation_fine/tmp/${label}.Promoter_proximal_intragenic.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.afterPPI.bed

  bedtools intersect -u \
    -a 14_signal_defined_annotation_fine/tmp/${label}.afterPPI.bed \
    -b 14_signal_defined_annotation_fine/tmp/first_exon_nonpromoter.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.First_intron.bed

  bedtools intersect -v \
    -a 14_signal_defined_annotation_fine/tmp/${label}.afterPPI.bed \
    -b 14_signal_defined_annotation_fine/tmp/${label}.First_intron.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.afterFirst.bed

  bedtools intersect -u \
    -a 14_signal_defined_annotation_fine/tmp/${label}.afterFirst.bed \
    -b 14_signal_defined_annotation_fine/tmp/other_exon.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.Other_exon.bed

  bedtools intersect -v \
    -a 14_signal_defined_annotation_fine/tmp/${label}.afterFirst.bed \
    -b 14_signal_defined_annotation_fine/tmp/${label}.Other_exon.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.afterOtherExon.bed

  bedtools intersect -u \
    -a 14_signal_defined_annotation_fine/tmp/${label}.afterOtherExon.bed \
    -b 14_signal_defined_annotation_fine/tmp/deep_intron.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.Deep_intron.bed

  bedtools intersect -v \
    -a 14_signal_defined_annotation_fine/tmp/${label}.afterOtherExon.bed \
    -b 14_signal_defined_annotation_fine/tmp/${label}.Deep_intron.bed \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/tmp/${label}.Distal.bed

  {
    awk -v OFS="\t" -v grp="$label" -v cls="Promoter" '{print $1,$2,$3,grp,cls}' \
      14_signal_defined_annotation_fine/tmp/${label}.Promoter.bed
    awk -v OFS="\t" -v grp="$label" -v cls="Promoter_proximal_intragenic" '{print $1,$2,$3,grp,cls}' \
      14_signal_defined_annotation_fine/tmp/${label}.Promoter_proximal_intragenic.bed
    awk -v OFS="\t" -v grp="$label" -v cls="First_intron" '{print $1,$2,$3,grp,cls}' \
      14_signal_defined_annotation_fine/tmp/${label}.First_intron.bed
    awk -v OFS="\t" -v grp="$label" -v cls="Other_exon" '{print $1,$2,$3,grp,cls}' \
      14_signal_defined_annotation_fine/tmp/${label}.Other_exon.bed
    awk -v OFS="\t" -v grp="$label" -v cls="Deep_intron" '{print $1,$2,$3,grp,cls}' \
      14_signal_defined_annotation_fine/tmp/${label}.Deep_intron.bed
    awk -v OFS="\t" -v grp="$label" -v cls="Distal" '{print $1,$2,$3,grp,cls}' \
      14_signal_defined_annotation_fine/tmp/${label}.Distal.bed
  } | LC_ALL=C sort -k1,1 -k2,2n \
  > 14_signal_defined_annotation_fine/HCC1806_ATAC_Tegto_signal_defined_${label}_6class.bed
}

annotate_fine 14_signal_defined_annotation_fine/tmp/UP.sorted.bed   UP
annotate_fine 14_signal_defined_annotation_fine/tmp/DOWN.sorted.bed DOWN

{
  printf "Group\tClass\tCount\n"
  awk 'BEGIN{OFS="\t"} {c[$5]++} END{for (k in c) print "UP",k,c[k]}' \
    14_signal_defined_annotation_fine/HCC1806_ATAC_Tegto_signal_defined_UP_6class.bed | sort -k1,1 -k2,2
  awk 'BEGIN{OFS="\t"} {c[$5]++} END{for (k in c) print "DOWN",k,c[k]}' \
    14_signal_defined_annotation_fine/HCC1806_ATAC_Tegto_signal_defined_DOWN_6class.bed | sort -k1,1 -k2,2
} > 14_signal_defined_annotation_fine/HCC1806_ATAC_Tegto_signal_defined_6class_summary.tsv

echo "Done:"
echo "  14_signal_defined_annotation_fine/HCC1806_ATAC_Tegto_signal_defined_UP_6class.bed"
echo "  14_signal_defined_annotation_fine/HCC1806_ATAC_Tegto_signal_defined_DOWN_6class.bed"
echo "  14_signal_defined_annotation_fine/HCC1806_ATAC_Tegto_signal_defined_6class_summary.tsv"

cat 14_signal_defined_annotation_fine/HCC1806_ATAC_Tegto_signal_defined_6class_summary.tsv
