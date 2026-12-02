#!/bin/bash
#SBATCH -J H3K9me3_chromsizes
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=2000
#SBATCH -t 00:15:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bowtie_env

mkdir -p qc logs

BAM="MCF7_Veh_H3K9me3_1_aln.bam"
OUT="qc/hg38.chrom.sizes.fromBAM.txt"

test -s "$BAM"

samtools view -H "$BAM" \
| awk 'BEGIN{OFS="\t"} $1=="@SQ"{
  sn=""; ln="";
  for(i=1;i<=NF;i++){
    if($i ~ /^SN:/) sn=substr($i,4);
    if($i ~ /^LN:/) ln=substr($i,4);
  }
  if(sn!="" && ln!="") print sn, ln;
}' > "$OUT"

echo "[OK] wrote $OUT"
wc -l "$OUT"
head -n 5 "$OUT"
