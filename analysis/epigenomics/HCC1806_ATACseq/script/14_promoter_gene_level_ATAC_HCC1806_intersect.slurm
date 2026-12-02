#!/bin/bash
#SBATCH -J HCC1806_ATAC_pint
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=8G
#SBATCH -t 0-02:00
#SBATCH -o 09_logs/HCC1806_ATAC_pint.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_pint.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

set +u
source ~/.bashrc
conda activate deseq2_env
Rscript script/14_promoter_gene_level_ATAC_HCC1806.R
conda deactivate
conda activate bedtools_env
set -u

bedtools intersect -wa -wb \
  -a 15_gene_level_volcano/tmp_peaks.bed \
  -b 15_gene_level_volcano/tmp_promoters.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 15_gene_level_volcano/HCC1806_promoter_peak_overlaps.tsv

echo "Done:"
echo "  15_gene_level_volcano/HCC1806_promoter_peak_overlaps.tsv"
