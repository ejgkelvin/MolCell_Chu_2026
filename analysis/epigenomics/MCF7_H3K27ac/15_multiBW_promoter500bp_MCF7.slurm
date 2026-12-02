#!/bin/bash
#SBATCH -J MCF7_ac_500bp
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=24G
#SBATCH -t 08:00:00
#SBATCH -o logs/MCF7_ac_500bp.%j.out
#SBATCH -e logs/MCF7_ac_500bp.%j.err

set -eo pipefail

mkdir -p logs \
         15_multiBW_promoter500bp \
         15_multiBW_promoter500bp/annotation \
         15_multiBW_promoter500bp/multiBigwigSummary

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh

# -----------------------------
# Inputs
# -----------------------------
GTF="$HOME/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
UNION_BED="counts/H3K27ac_union_peaks.bed"

OUTDIR="15_multiBW_promoter500bp"
ANNODIR="${OUTDIR}/annotation"
MBSUMDIR="${OUTDIR}/multiBigwigSummary"

TSS_BED="${ANNODIR}/hg38_TSS_transcripts.bed"
PROM2KB_BED="${ANNODIR}/hg38_TSS_promoter2kb.bed"
WINDOW500_BED="${ANNODIR}/MCF7_unionPeaks_centered500bp.bed"
WINDOW500_CLOSEST="${ANNODIR}/MCF7_unionPeaks_centered500bp.closestTSS.tsv"
WINDOW500_PROM="${ANNODIR}/MCF7_unionPeaks_centered500bp.promoter2kb.tsv"
WINDOW500_PROM_BED="${ANNODIR}/MCF7_unionPeaks_centered500bp.promoter2kb.bed"

# -----------------------------
# bedtools env
# -----------------------------
set +u
conda activate bedtools_env
set -u

# -----------------------------
# 1. TSS BED from transcript features
# BED6: chr start end gene_name transcript_id strand
# -----------------------------
awk -F '\t' 'BEGIN{OFS="\t"}
  $0 !~ /^#/ && $3=="transcript" {
    chr=$1; txStart=$4; txEnd=$5; strand=$7;

    n=split($9,a,";");
    gene_name="NA";
    tx_id="NA";
    for(i=1;i<=n;i++){
      gsub(/^[ \t]+|[ \t]+$/,"",a[i]);
      if(a[i] ~ /^gene_name /){
        gene_name=a[i];
        sub(/^gene_name "/,"",gene_name);
        sub(/"$/,"",gene_name);
      }
      if(a[i] ~ /^transcript_id /){
        tx_id=a[i];
        sub(/^transcript_id "/,"",tx_id);
        sub(/"$/,"",tx_id);
      }
    }

    if(strand=="+"){
      tss=txStart;
    } else if(strand=="-"){
      tss=txEnd;
    } else {
      next;
    }

    print chr, tss-1, tss, gene_name, tx_id, strand;
  }' "$GTF" \
| LC_ALL=C sort -k1,1 -k2,2n -k3,3n \
> "$TSS_BED"

# -----------------------------
# 2. promoter BED = TSS +/- 2 kb
# merge overlapping promoters, keep gene names collapsed
# -----------------------------
awk 'BEGIN{OFS="\t"}{
  chr=$1; tss0=$2; tss1=$3; gene=$4; tx=$5; strand=$6;
  start=tss1-2000; if(start<1) start=1;
  end=tss1+2000;
  print chr, start-1, end, gene, tx, strand;
}' "$TSS_BED" \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - -c 4,5,6 -o distinct,distinct,distinct \
> "$PROM2KB_BED"

# -----------------------------
# 3. center union peaks to fixed 500-bp windows
# BED4: chr start end window_id
# -----------------------------
awk 'BEGIN{OFS="\t"}
{
  chr=$1; s=$2; e=$3;
  mid=int((s+e)/2);
  ws=mid-250; if(ws<0) ws=0;
  we=ws+500;
  print chr, ws, we, "win_"NR;
}' "$UNION_BED" \
| LC_ALL=C sort -k1,1 -k2,2n \
> "$WINDOW500_BED"

# -----------------------------
# 4. closest TSS annotation
# output: window BED + closest TSS BED + distance
# -----------------------------
bedtools closest -a "$WINDOW500_BED" -b "$TSS_BED" -d \
> "$WINDOW500_CLOSEST"

# -----------------------------
# 5. keep promoter-overlapping windows only
# -----------------------------
bedtools intersect -wa -u \
  -a "$WINDOW500_BED" \
  -b "$PROM2KB_BED" \
| LC_ALL=C sort -k1,1 -k2,2n \
> "$WINDOW500_PROM_BED"

# also keep annotation rows for promoter windows
bedtools intersect -wa -u \
  -a "$WINDOW500_CLOSEST" \
  -b "$PROM2KB_BED" \
> "$WINDOW500_PROM"

echo "All 500-bp windows: $(wc -l < "$WINDOW500_BED")"
echo "Promoter 500-bp windows: $(wc -l < "$WINDOW500_PROM_BED")"

# -----------------------------
# 6. multiBigwigSummary on promoter 500-bp windows
# -----------------------------
set +u
conda activate deeptools_env
set -u

multiBigwigSummary BED-file \
  --BED "$WINDOW500_PROM_BED" \
  --bwfiles \
    03_bigwig/MCF7_Veh_1.CPM.bw \
    03_bigwig/MCF7_Veh_2.CPM.bw \
    03_bigwig/MCF7_Veh_3.CPM.bw \
    03_bigwig/MCF7_Tegto_1.CPM.bw \
    03_bigwig/MCF7_Tegto_2.CPM.bw \
    03_bigwig/MCF7_Tegto_3.CPM.bw \
  --outFileName "${MBSUMDIR}/MCF7_promoter500bp_multiBigwigSummary.npz" \
  --outRawCounts "${MBSUMDIR}/MCF7_promoter500bp_multiBigwigSummary.tab" \
  --numberOfProcessors 4

echo "Done."
