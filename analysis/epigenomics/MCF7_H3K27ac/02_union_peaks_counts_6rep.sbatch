#!/bin/bash
#SBATCH -J MCF7_H3K27ac_counts
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 06:00:00
#SBATCH -o slurm_counts_%j.out
#SBATCH -e slurm_counts_%j.err

set -euo pipefail

# Avoid conda hook failures under nounset
set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env
set -u

echo "[INFO] Host: $(hostname)"
echo "[INFO] PWD:  $(pwd)"

PEAKDIR="peaks/macs2_q0.01"
OUTDIR="counts"
mkdir -p "${OUTDIR}"

# -----------------------------
# Inputs: 6 replicate BAMs
# -----------------------------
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

# -----------------------------
# Inputs: 6 MACS2 narrowPeak files
# MACS2 naming: <prefix>_peaks.narrowPeak
# Our prefix is the BAM basename (without .bam)
# -----------------------------
NP=(
  "${PEAKDIR}/MCF7_Veh_H3K27ac_1_aln_peaks.narrowPeak"
  "${PEAKDIR}/MCF7_Veh_H3K27ac_2_aln_peaks.narrowPeak"
  "${PEAKDIR}/MCF7_Veh_H3K27ac_3_aln_peaks.narrowPeak"
  "${PEAKDIR}/MCF7_Tegto_H3K27ac_1_aln_peaks.narrowPeak"
  "${PEAKDIR}/MCF7_Tegto_H3K27ac_2_aln_peaks.narrowPeak"
  "${PEAKDIR}/MCF7_Tegto_H3K27ac_3_aln_peaks.narrowPeak"
)

for p in "${NP[@]}"; do
  [[ -s "$p" ]] || { echo "[ERROR] Missing narrowPeak: $p"; exit 1; }
done

# -----------------------------
# 1) Build union peak BED (merge overlaps)
# -----------------------------
cat "${NP[@]}" \
  | awk 'BEGIN{OFS="\t"} {print $1,$2,$3}' \
  | sort -k1,1 -k2,2n \
  | bedtools merge -i - \
  > "${OUTDIR}/H3K27ac_union_peaks.bed"

echo "[INFO] Union peaks:"
wc -l "${OUTDIR}/H3K27ac_union_peaks.bed"

# -----------------------------
# 2) Count reads in union peaks
# Prefer featureCounts; fallback to bedtools multicov.
# -----------------------------
set +e
module load subread 2>/dev/null
FCBIN="$(command -v featureCounts 2>/dev/null)"
set -e

if [[ -n "${FCBIN}" ]]; then
  echo "[INFO] Using featureCounts: ${FCBIN}"

  # Convert BED to SAF (featureCounts expects 1-based Start)
  awk 'BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"}
       {print "peak_"NR,$1,$2+1,$3,"."}' \
    "${OUTDIR}/H3K27ac_union_peaks.bed" > "${OUTDIR}/H3K27ac_union_peaks.saf"

  featureCounts \
    -a "${OUTDIR}/H3K27ac_union_peaks.saf" \
    -F SAF \
    -o "${OUTDIR}/H3K27ac_featureCounts.txt" \
    -T ${SLURM_CPUS_PER_TASK} \
    -p -B -C \
    "${BAMS[@]}"

  echo "[INFO] Wrote: ${OUTDIR}/H3K27ac_featureCounts.txt"

else
  echo "[WARN] featureCounts not found; using bedtools multicov instead."
  bedtools multicov -bams "${BAMS[@]}" -bed "${OUTDIR}/H3K27ac_union_peaks.bed" \
    > "${OUTDIR}/H3K27ac_multicov.tsv"

  echo "[INFO] Wrote: ${OUTDIR}/H3K27ac_multicov.tsv"
fi

echo "[INFO] Done. Output directory listing:"
ls -lh "${OUTDIR}" | sed -n '1,200p'
