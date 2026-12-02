#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-4:00
#SBATCH -n 4
#SBATCH --mem 16G
#SBATCH --job-name mBS_unionSummits
#SBATCH -o %j.multiBWS.out
#SBATCH -e %j.multiBWS.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

cd "$SLURM_SUBMIT_DIR"

# If needed, uncomment to activate conda:
# source ~/.bashrc
# conda activate deeptools_env

which multiBigwigSummary
multiBigwigSummary --version

multiBigwigSummary BED-file \
  --bwfiles ./DMSO1_aln.bam.bw ./DMSO2_aln.bam.bw ./DMSO3_aln.bam.bw \
            ./PF1_aln.bam.bw ./PF2_aln.bam.bw ./PF3_aln.bam.bw \
  --labels DMSO1 DMSO2 DMSO3 PF1 PF2 PF3 \
  --BED DU145_BRD4ChIPseq_union_summits_500bp.bed \
  --outFileName chipSignals_DU145_BRD4ChIPseq_union_summits_500bp.npz \
  --outRawCounts chipSignals_DU145_BRD4ChIPseq_union_summits_500bp.tab

