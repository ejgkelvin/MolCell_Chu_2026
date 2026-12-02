#!/bin/bash
#SBATCH -J HCC1806_ATAC_anno
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=8G
#SBATCH -t 0-02:00
#SBATCH -o 09_logs/HCC1806_ATAC_anno.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_anno.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

mkdir -p 10_anno

GTF=~/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf

awk -F '\t' 'BEGIN{OFS="\t"}
$0 !~ /^#/ && $3=="transcript" {
  chr=$1
  start=$4
  end=$5
  strand=$7
  attrs=$9

  transcript_id=""
  gene_id=""
  gene_name=""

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
    } else {
      next
    }

    if (tss0 < 0) tss0 = 0

    print chr, tss0, tss1, transcript_id, gene_id, gene_name, strand
  }
}' "$GTF" \
| LC_ALL=C sort -k1,1 -k2,2n \
> 10_anno/hg38.v32.TSS.transcripts.1bp.raw.bed

awk 'BEGIN{OFS="\t"}
{
  chr=$1
  tss0=$2
  tss1=$3
  transcript_id=$4
  gene_id=$5
  gene_name=$6
  strand=$7

  pstart = tss0 - 2000
  pend   = tss1 + 2000
  if (pstart < 0) pstart = 0

  print chr, pstart, pend, transcript_id, gene_id, gene_name, strand
}' 10_anno/hg38.v32.TSS.transcripts.1bp.raw.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 10_anno/hg38.v32.promoter_TSSpm2kb.raw.bed

awk 'BEGIN{OFS="\t"} !seen[$4]++' \
  10_anno/hg38.v32.TSS.transcripts.1bp.raw.bed \
> 10_anno/hg38.v32.TSS.transcripts.1bp.canon.bed

awk 'BEGIN{OFS="\t"} !seen[$4]++' \
  10_anno/hg38.v32.promoter_TSSpm2kb.raw.bed \
> 10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed

echo "Done:"
wc -l 10_anno/hg38.v32.TSS.transcripts.1bp.raw.bed
wc -l 10_anno/hg38.v32.TSS.transcripts.1bp.canon.bed
wc -l 10_anno/hg38.v32.promoter_TSSpm2kb.raw.bed
wc -l 10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed
