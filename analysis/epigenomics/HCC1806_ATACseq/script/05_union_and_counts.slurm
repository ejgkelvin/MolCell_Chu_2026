#!/bin/bash
#SBATCH -J HCC1806_ATAC_COUNTS
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 08:00:00
#SBATCH -o 09_logs/%x.%j.out
#SBATCH -e 09_logs/%x.%j.err

export BASHRCSOURCED=1
set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env

command -v bedtools >/dev/null 2>&1 || { echo "ERROR: bedtools not found in bedtools_env"; exit 1; }
command -v featureCounts >/dev/null 2>&1 || { echo "ERROR: featureCounts not found (install: conda install -c bioconda subread)"; exit 1; }

mkdir -p 05_union 06_counts

echo "[union] building union peaks from 04_macs2/*.narrowPeak"
ls 04_macs2/*.narrowPeak >/dev/null 2>&1 || { echo "ERROR: no narrowPeak files in 04_macs2/"; exit 1; }

cat 04_macs2/*.narrowPeak | cut -f1-3 | sort -k1,1 -k2,2n | \
  bedtools merge -i - > 05_union/HCC1806_ATAC_unionPeaks.bed

awk 'BEGIN{OFS="\t"}{print "peak_"NR, $1, $2, $3, "."}' \
  05_union/HCC1806_ATAC_unionPeaks.bed > 06_counts/HCC1806_ATAC_unionPeaks.saf

BAMS=(
  02_shift/HCC1806DMSO1_aln.tn5shift.bam
  02_shift/HCC1806DMSO2_aln.tn5shift.bam
  02_shift/HCC1806DMSO3_aln.tn5shift.bam
  02_shift/HCC1806PF1_aln.tn5shift.bam
  02_shift/HCC1806PF2_aln.tn5shift.bam
  02_shift/HCC1806PF3_aln.tn5shift.bam
)

echo "[featureCounts] paired-end fragment counting"
featureCounts \
  -T 8 \
  -p -B -C \
  -a 06_counts/HCC1806_ATAC_unionPeaks.saf \
  -F SAF \
  -o 06_counts/HCC1806_ATAC_unionPeaks.featureCounts.txt \
  "${BAMS[@]}"

conda deactivate
echo "Done."
