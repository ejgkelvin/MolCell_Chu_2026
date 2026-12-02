#!/bin/bash
#SBATCH -J union_multicov_K27me3
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 10:00:00
#SBATCH -o logs/slurm_union_multicov_%j.out
#SBATCH -e logs/slurm_union_multicov_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

mkdir -p logs downstream counts

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env
set -u

# Inputs
PEAKDIR="downstream/macs2"
PEAKS=( ${PEAKDIR}/*_peaks.broadPeak )

# Sanity checks
if [[ ! -d "$PEAKDIR" ]]; then
  echo "ERROR: $PEAKDIR not found"; exit 2
fi
if ls ${PEAKDIR}/*_peaks.broadPeak >/dev/null 2>&1; then
  :
else
  echo "ERROR: no broadPeak files found in $PEAKDIR"; ls -lh "$PEAKDIR" || true; exit 3
fi

echo "[INFO] Peak files:"
ls -lh ${PEAKDIR}/*_peaks.broadPeak

# 1) Union peaks
echo "[INFO] Building union peaks BED..."
cat ${PEAKDIR}/*_peaks.broadPeak \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3}' \
  | sort -k1,1 -k2,2n \
  | bedtools merge -i - \
  > downstream/union_peaks.bed

echo "[INFO] union_peaks.bed lines: $(wc -l < downstream/union_peaks.bed)"
ls -lh downstream/union_peaks.bed

# 2) Multicov counts over union peaks
BAMS=(
  bam/MCF7_Veh_H3K27me3_1_aln.bam
  bam/MCF7_Veh_H3K27me3_2_aln.bam
  bam/MCF7_Tegto_H3K27me3_1_aln.bam
  bam/MCF7_Tegto_H3K27me3_2_aln.bam
)

for b in "${BAMS[@]}"; do
  [[ -s "$b" ]] || { echo "ERROR: missing/empty BAM: $b"; exit 4; }
  [[ -s "${b}.bai" ]] || [[ -s "${b%.bam}.bam.bai" ]] || [[ -s "${b}.csi" ]] || {
    echo "WARNING: no BAM index detected for $b (multicov can be slower)."
  }
done

echo "[INFO] Running bedtools multicov (this is the slow step)..."
bedtools multicov -bams "${BAMS[@]}" -bed downstream/union_peaks.bed \
  > counts/H3K27me3_multicov.tsv

echo "[INFO] multicov output lines: $(wc -l < counts/H3K27me3_multicov.tsv)"
echo "[INFO] First 3 lines:"
head -n 3 counts/H3K27me3_multicov.tsv

ls -lh counts/H3K27me3_multicov.tsv
echo "[DONE]"
