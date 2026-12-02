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
  --bwfiles ./WT2_aln.bam.bw ./WT3_aln.bam.bw \
            ./AA1_aln.bam.bw ./AA3_aln.bam.bw \
  --labels WT1 WT2 AA1 AA2 \
  --BED DU145AA_FlagCUTRUN_union_summits_500bp.bed \
  --outFileName chipSignals_DU145AA_FlagCUTRUN_union_summits_500bp.npz \
  --outRawCounts chipSignals_DU145AA_FlagCUTRUN_union_summits_500bp.tab

