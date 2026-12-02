#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-02:00
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH --job-name MB468_H3K27ac_union
#SBATCH -o logs/%j.union.out
#SBATCH -e logs/%j.union.err

set -eo pipefail
mkdir -p logs downstream counts

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

PEAKDIR=04_peaks_macs2
IN=02_alignment

# Union peaks
cat ${PEAKDIR}/MB468_Veh_*_peaks.narrowPeak ${PEAKDIR}/MB468_Tegto_*_peaks.narrowPeak \
| awk 'BEGIN{OFS="\t"}{print $1,$2,$3}' \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - \
> downstream/union_peaks.bed

# Counts in fixed sample order: Veh then Tegto
bedtools multicov -bed downstream/union_peaks.bed \
  -bams \
    ${IN}/MB468_Veh_1.sorted.bam \
    ${IN}/MB468_Veh_2.sorted.bam \
    ${IN}/MB468_Tegto_1.sorted.bam \
    ${IN}/MB468_Tegto_2.sorted.bam \
> counts/H3K27ac_multicov.tsv

echo "[INFO] Done: $(date)"
