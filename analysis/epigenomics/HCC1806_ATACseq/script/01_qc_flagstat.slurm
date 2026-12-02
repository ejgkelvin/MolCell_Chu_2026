#!/bin/bash
#SBATCH -J HCC1806_ATAC_QC
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=6G
#SBATCH -t 02:00:00
#SBATCH -o 09_logs/%x.%j.out
#SBATCH -e 09_logs/%x.%j.err

set -eo pipefail

# conda (no ~/.bashrc to avoid /etc/bashrc unbound var issues)
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bowtie_env

command -v samtools >/dev/null 2>&1 || { echo "ERROR: samtools not found"; exit 1; }

BAMS=(
  HCC1806DMSO1_aln.bam HCC1806DMSO2_aln.bam HCC1806DMSO3_aln.bam
  HCC1806PF1_aln.bam   HCC1806PF2_aln.bam   HCC1806PF3_aln.bam
)

mkdir -p 01_qc 09_logs

for b in "${BAMS[@]}"; do
  base="${b%.bam}"

  echo "[flagstat] $b"
  samtools flagstat -@ 2 "$b" > "01_qc/${base}.flagstat.txt"

  echo "[complexity proxy] $b"
  samtools view -@ 2 -F 0x904 "$b" | awk '{print $1}' | sort | uniq -c | \
    awk 'BEGIN{tot=0;uniq=0} {tot+=$1; uniq++} END{print "TOTAL_READS\t"tot"\nUNIQUE_NAMES\t"uniq}' \
    > "01_qc/${base}.readname_complexity.txt"
done

conda deactivate
echo "Done."
