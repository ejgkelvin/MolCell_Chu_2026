#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-01:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH --job-name makeTSS_MCF7
#SBATCH -o logs/%j.makeTSS.out
#SBATCH -e logs/%j.makeTSS.err

set -euo pipefail
mkdir -p logs downstream/annotation_bedtools

GTF=/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf
OUT=downstream/annotation_bedtools/tss.bed

# Extract gene rows, parse gene_id/gene_name, make 1bp TSS, then bed-like 6 cols
awk 'BEGIN{FS="\t"; OFS="\t"}
$0 !~ /^#/ && $3=="gene" {
  chr=$1; start=$4; end=$5; strand=$7; attr=$9;

  gene_id="NA"; gene_name="NA";
  if (match(attr, /gene_id "([^"]+)"/, a)) gene_id=a[1];
  if (match(attr, /gene_name "([^"]+)"/, b)) gene_name=b[1];

  # GTF is 1-based inclusive. BED is 0-based half-open.
  if (strand=="+") { tss0=start-1; tss1=start; }
  else             { tss0=end-1;   tss1=end; }

  if (tss0<0) tss0=0;
  print chr, tss0, tss1, gene_id, gene_name, strand;
}' "${GTF}" \
| awk 'BEGIN{OFS="\t"} $1 ~ /^chr/ {print}' \
| LC_ALL=C sort -k1,1 -k2,2n \
> "${OUT}"

echo "[OK] Wrote: ${OUT}"
wc -l "${OUT}"
