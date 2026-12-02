#!/bin/bash
#SBATCH -J HCC1806_ATAC_sig
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=8G
#SBATCH -t 0-02:00
#SBATCH -o 09_logs/HCC1806_ATAC_sig.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_sig.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

set +u
source ~/.bashrc
conda activate deseq2_env
set -u

Rscript script/08_signal_defined_from_mBW_HCC1806_ATAC.R
