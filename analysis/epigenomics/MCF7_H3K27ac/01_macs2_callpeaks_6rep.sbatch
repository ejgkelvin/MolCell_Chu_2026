#!/bin/bash
#SBATCH -J MCF7_H3K27ac_macs2
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 06:00:00
#SBATCH -o slurm_macs2_%j.out
#SBATCH -e slurm_macs2_%j.err

set -euo pipefail

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate macs2_env
set -u

echo "[INFO] Host: $(hostname)"
echo "[INFO] PWD:  $(pwd)"
echo "[INFO] macs2: $(which macs2)"

BAMS=(
  MCF7_Veh_H3K27ac_1_aln.bam
  MCF7_Veh_H3K27ac_2_aln.bam
  MCF7_Veh_H3K27ac_3_aln.bam
  MCF7_Tegto_H3K27ac_1_aln.bam
  MCF7_Tegto_H3K27ac_2_aln.bam
  MCF7_Tegto_H3K27ac_3_aln.bam
)

for b in "${BAMS[@]}"; do
  [[ -s "$b" ]] || { echo "[ERROR] Missing BAM: $b"; exit 1; }
  [[ -s "${b}.bai" ]] || samtools index "$b"
done

OUTDIR="peaks/macs2_q0.01"
mkdir -p "${OUTDIR}"

for b in "${BAMS[@]}"; do
  s="${b%.bam}"
  echo "[INFO] Calling peaks for: ${s}"
  macs2 callpeak \
    -t "${b}" \
    -f BAMPE \
    -g hs \
    -q 0.01 \
    --keep-dup all \
    --call-summits \
    --nomodel \
    --extsize 150 \
    --shift -75 \
    -n "${s}" \
    --outdir "${OUTDIR}"
done

echo "[INFO] Done. narrowPeak files:"
ls -lh "${OUTDIR}"/*.narrowPeak | sed -n '1,200p'
