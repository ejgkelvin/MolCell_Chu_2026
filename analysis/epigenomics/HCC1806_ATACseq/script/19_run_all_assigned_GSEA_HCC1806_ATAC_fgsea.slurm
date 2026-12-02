#!/bin/bash
#SBATCH -J HCC1806_ATAC_aGSEA
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=12G
#SBATCH -t 0-02:00
#SBATCH -o 09_logs/HCC1806_ATAC_aGSEA.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_aGSEA.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

set +u
source ~/.bashrc
conda activate deseq2_env
set -u

Rscript script/19_all_assigned_GSEA_HCC1806_ATAC_fgsea.R
