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
  --bwfiles ./Ctr_1_aln.bw ./Ctr_2_aln.bw ./Ctr_3_aln.bw \
            ./E1_1_aln.bw ./E1_2_aln.bw ./E1_3_aln.bw \
  --labels Ctr_1 Ctr_2 Ctr_3 E1_1 E1_2 E1_3 \
  --BED ISG_promoters_2kbp_hg38.bed \
  --outFileName chipSignals_ISG_promoters_2kb.npz \
  --outRawCounts chipSignals_ISG_promoters_2kb.tab

