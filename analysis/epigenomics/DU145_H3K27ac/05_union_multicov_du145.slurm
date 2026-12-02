#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-03:00
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH --job-name DU145_H3K27ac_union
#SBATCH -o logs/%j.union.out
#SBATCH -e logs/%j.union.err

set -eo pipefail
mkdir -p logs downstream counts

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

PEAKDIR=04_peaks_macs2
IN=bam

cat ${PEAKDIR}/DU145_Veh_*_peaks.narrowPeak ${PEAKDIR}/DU145_Tegto_*_peaks.narrowPeak \
| awk 'BEGIN{OFS="\t"}{print $1,$2,$3}' \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - \
> downstream/union_peaks.bed

bedtools multicov -bed downstream/union_peaks.bed \
  -bams \
    ${IN}/DU145_Veh_1.bam \
    ${IN}/DU145_Veh_2.bam \
    ${IN}/DU145_Veh_3.bam \
    ${IN}/DU145_Tegto_1.bam \
    ${IN}/DU145_Tegto_2.bam \
    ${IN}/DU145_Tegto_3.bam \
> counts/H3K27ac_multicov.tsv

echo "[INFO] Done: $(date)"
