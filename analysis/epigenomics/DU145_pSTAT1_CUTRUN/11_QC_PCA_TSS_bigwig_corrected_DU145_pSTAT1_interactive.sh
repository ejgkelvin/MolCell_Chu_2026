#!/bin/bash
set -euo pipefail

mkdir -p logs qc_TSS_corrected tss_bed

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

GTF="$HOME/sicinskilab/reference_data/Homo_sapiens.GRCh38.94.gtf"
FAI="$HOME/sicinskilab/reference_data/hg38.fa.fai"
CHROMSIZES="tss_bed/hg38.chrom.sizes"
TSS2KB_RAW="tss_bed/GRCh38.94.protein_coding.transcript_TSS.plusminus2kb.raw.bed"
TSS2KB="tss_bed/GRCh38.94.protein_coding.transcript_TSS.plusminus2kb.clipped.bed"

[[ -f "$GTF" ]] || { echo "Missing GTF: $GTF"; exit 1; }
[[ -f "$FAI" ]] || { echo "Missing FAI: $FAI"; exit 1; }

cut -f1,2 "$FAI" > "$CHROMSIZES"

BWS=(
  "bigwig_corrected/DU145_Veh_1.CPM.bw"
  "bigwig_corrected/DU145_Veh_2.CPM.bw"
  "bigwig_corrected/DU145_Veh_3.CPM.bw"
  "bigwig_corrected/DU145_Tegto_1.CPM.bw"
  "bigwig_corrected/DU145_Tegto_2.CPM.bw"
  "bigwig_corrected/DU145_Tegto_3.CPM.bw"
)

LABELS=(
  "Veh_1"
  "Veh_2"
  "Veh_3"
  "Tegto_1"
  "Tegto_2"
  "Tegto_3"
)

for bw in "${BWS[@]}"; do
  [[ -f "$bw" ]] || { echo "Missing bigWig: $bw"; exit 1; }
done

# Build BED3 TSS +/- 2 kb from protein-coding transcripts
# Convert Ensembl chrom names to UCSC-style chr names
awk 'BEGIN{FS=OFS="\t"}
$0 !~ /^#/ && $3=="transcript" && $9 ~ /gene_biotype "protein_coding"|gene_type "protein_coding"/ {
  chr=$1
  if (chr !~ /^chr/) chr="chr" chr
  if (chr=="chrMT") chr="chrM"

  # keep only standard chromosomes
  if (chr !~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)$/) next

  start=$4
  end=$5
  strand=$7

  if (strand=="+") {
    tss=start-1
  } else if (strand=="-") {
    tss=end-1
  } else {
    next
  }

  s=tss-2000
  e=tss+2001
  if (s < 0) s=0

  print chr, s, e
}' "$GTF" \
| sort -k1,1 -k2,2n -k3,3n \
> "$TSS2KB_RAW"

# Clip to chromosome sizes and drop invalid rows
awk 'BEGIN{FS=OFS="\t"}
NR==FNR {cs[$1]=$2; next}
{
  if (!($1 in cs)) next
  if ($2 < 0) $2=0
  if ($3 > cs[$1]) $3=cs[$1]
  if ($2 < $3) print
}' "$CHROMSIZES" "$TSS2KB_RAW" \
| sort -k1,1 -k2,2n -k3,3n \
> "$TSS2KB"

# switch to deeptools env
conda deactivate
set +u
conda activate deeptools_env
set -u

multiBigwigSummary BED-file \
  --bwfiles "${BWS[@]}" \
  --labels "${LABELS[@]}" \
  --BED "$TSS2KB" \
  -out qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_multiBigwigSummary.npz \
  --outRawCounts qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_multiBigwigSummary.counts.tab

plotPCA \
  -in qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_multiBigwigSummary.npz \
  -o qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_PCA.pdf \
  --outFileNameData qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_PCA.tab \
  --plotTitle "DU145 pSTAT1 CUT&RUN PCA on TSS ±2 kb signal" \
  --transpose \
  --colors red red red blue blue blue

plotCorrelation \
  -in qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_multiBigwigSummary.npz \
  --corMethod pearson \
  --whatToPlot heatmap \
  --colorMap RdYlBu \
  --plotNumbers \
  --plotTitle "DU145 pSTAT1 CUT&RUN Pearson correlation on TSS ±2 kb signal" \
  -o qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_correlation_heatmap.pearson.pdf \
  --outFileCorMatrix qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_correlation_pearson.tab

plotCorrelation \
  -in qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_multiBigwigSummary.npz \
  --corMethod spearman \
  --whatToPlot heatmap \
  --colorMap RdYlBu \
  --plotNumbers \
  --plotTitle "DU145 pSTAT1 CUT&RUN Spearman correlation on TSS ±2 kb signal" \
  -o qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_correlation_heatmap.spearman.pdf \
  --outFileCorMatrix qc_TSS_corrected/DU145_pSTAT1_corrected.TSS_correlation_spearman.tab

echo "TSS-based QC finished."
