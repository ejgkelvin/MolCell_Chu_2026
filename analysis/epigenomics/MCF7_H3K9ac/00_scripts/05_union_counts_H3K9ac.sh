#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-04:00
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH --job-name MCF7_H3K9ac_union
#SBATCH -o logs/%j.union.out
#SBATCH -e logs/%j.union.err

set -eo pipefail
mkdir -p logs 06_union_counts

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

PEAKDIR=05_macs2
BAMDIR=02_alignment
OUT=06_union_counts

cat ${PEAKDIR}/*_peaks.narrowPeak \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3}' \
  | sort -k1,1 -k2,2n \
  | bedtools merge -i - \
  > ${OUT}/union_peaks.bed

bedtools multicov -bams \
  ${BAMDIR}/MCF7_Veh_1_H3K9ac.sorted.bam \
  ${BAMDIR}/MCF7_Veh_2_H3K9ac.sorted.bam \
  ${BAMDIR}/MCF7_Tegto_1_H3K9ac.sorted.bam \
  ${BAMDIR}/MCF7_Tegto_2_H3K9ac.sorted.bam \
  -bed ${OUT}/union_peaks.bed \
  > ${OUT}/union_peaks.multicov.tsv

{
  echo -e "chr\tstart\tend\tMCF7_Veh_1\tMCF7_Veh_2\tMCF7_Tegto_1\tMCF7_Tegto_2"
  cat ${OUT}/union_peaks.multicov.tsv
} > ${OUT}/counts_with_header.tsv
