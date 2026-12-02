#!/bin/bash
#SBATCH -J DU145_ATAC_TSS
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=10G
#SBATCH -t 03:00:00
#SBATCH -o 09_logs/%x.%j.out
#SBATCH -e 09_logs/%x.%j.err

export BASHRCSOURCED=1
set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env

mkdir -p 10_anno

GTF="/home/cc452/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
if [ ! -e "$GTF" ]; then
  echo "ERROR: GTF not found: $GTF"
  exit 1
fi

# 1bp TSS BED from transcripts:
# chr start end gene_name gene_id strand
awk -F'\t' '
  BEGIN{OFS="\t"}
  $0 !~ /^#/ && $3=="transcript" {
    gene_id=""; gene_name="";
    n=split($9,a,";");
    for(i=1;i<=n;i++){
      gsub(/^ +| +$/,"",a[i]);
      if(a[i] ~ /^gene_id /){gene_id=a[i]; sub(/^gene_id "/,"",gene_id); sub(/"$/,"",gene_id)}
      if(a[i] ~ /^gene_name /){gene_name=a[i]; sub(/^gene_name "/,"",gene_name); sub(/"$/,"",gene_name)}
    }
    if(gene_id=="" || gene_name=="") next;
    chr=$1; strand=$7;
    if(strand=="+"){tss=$4-1} else if(strand=="-"){tss=$5-1} else next;
    if(tss<0) tss=0;
    print chr, tss, tss+1, gene_name, gene_id, strand;
  }
' "$GTF" | sort -k1,1 -k2,2n | bedtools sort -i - > 10_anno/hg38.v32.TSS.transcripts.1bp.bed

# promoter ±2kb
awk 'BEGIN{OFS="\t"}{s=$2-2000; e=$3+2000; if(s<0)s=0; print $1,s,e,$4,$5,$6}' \
  10_anno/hg38.v32.TSS.transcripts.1bp.bed | bedtools sort -i - > 10_anno/hg38.v32.promoter_TSSpm2kb.bed

# quick counts
echo "TSS lines: $(wc -l < 10_anno/hg38.v32.TSS.transcripts.1bp.bed)"
echo "Promoter lines: $(wc -l < 10_anno/hg38.v32.promoter_TSSpm2kb.bed)"

conda deactivate
echo "Done."
