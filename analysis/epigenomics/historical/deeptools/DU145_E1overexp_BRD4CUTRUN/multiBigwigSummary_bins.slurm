#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-4:00
#SBATCH -n 4
#SBATCH --mem 16G
#SBATCH --job-name mBS_bins_BED
#SBATCH -o %j.multiBWS.out
#SBATCH -e %j.multiBWS.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

cd "$SLURM_SUBMIT_DIR"

# If you need explicit conda activation, uncomment these two lines:
# source ~/.bashrc
# conda activate deeptools_env

which multiBigwigSummary
multiBigwigSummary --version

multiBigwigSummary BED-file \
  --bwfiles ./Ctr_1_aln.bw ./Ctr_2_aln.bw ./Ctr_3_aln.bw \
            ./E1_1_aln.bw ./E1_2_aln.bw ./E1_3_aln.bw \
  --labels Ctr_1 Ctr_2 Ctr_3 E1_1 E1_2 E1_3 \
  --BED hg38_1kb_bins.bed \
  --outFileName chipSignals_bins.npz \
  --outRawCounts chipSignals_bins.tab







