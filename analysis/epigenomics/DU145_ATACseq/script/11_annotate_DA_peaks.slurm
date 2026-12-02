#!/bin/bash
#SBATCH -J DU145_ATAC_ANNO
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=12G
#SBATCH -t 04:00:00
#SBATCH -o 09_logs/%x.%j.out
#SBATCH -e 09_logs/%x.%j.err

export BASHRCSOURCED=1
set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env

mkdir -p 10_anno/out

TSS="10_anno/hg38.v32.TSS.transcripts.1bp.canon.bed"
PROM="10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed"

UP="07_deseq2/bed/DU145_ATAC_PF_up.padj0.05_lfc0.5.sorted.bed"
DN="07_deseq2/bed/DU145_ATAC_PF_down.padj0.05_lfc0.5.sorted.bed"

for f in "$UP" "$DN" "$TSS" "$PROM"; do
  [ -e "$f" ] || { echo "ERROR: missing $f"; exit 1; }
done

annot_one () {
  inbed="$1"
  outtsv="$2"

  # IMPORTANT: -t first prevents multiple rows per peak when ties occur
  bedtools closest -t first -d -a "$inbed" -b "$TSS" > 10_anno/out/tmp.closest.tsv

  bedtools intersect -u -a "$inbed" -b "$PROM" > 10_anno/out/tmp.promoter_hits.bed
  cut -f4 10_anno/out/tmp.promoter_hits.bed | sort -u > 10_anno/out/tmp.promoter_peakids.txt

  awk -v OFS="\t" '
    BEGIN{
      while((getline line < "10_anno/out/tmp.promoter_peakids.txt")>0){prom[line]=1}
    }
    {
      peak_id=$4
      promoter = (peak_id in prom) ? "TRUE" : "FALSE"
      print $1,$2,$3,$4,$5,$6,$10,$11,$12,$13,promoter
    }
  ' 10_anno/out/tmp.closest.tsv > "$outtsv"

  rm -f 10_anno/out/tmp.closest.tsv 10_anno/out/tmp.promoter_hits.bed 10_anno/out/tmp.promoter_peakids.txt
}

annot_one "$UP" "10_anno/out/DU145_ATAC_PF_up.padj0.05_lfc0.5.annot.tsv"
annot_one "$DN" "10_anno/out/DU145_ATAC_PF_down.padj0.05_lfc0.5.annot.tsv"

echo "Line counts:"
wc -l "$UP" "$DN" 10_anno/out/DU145_ATAC_PF_up.padj0.05_lfc0.5.annot.tsv 10_anno/out/DU145_ATAC_PF_down.padj0.05_lfc0.5.annot.tsv

conda deactivate
echo "Done."
