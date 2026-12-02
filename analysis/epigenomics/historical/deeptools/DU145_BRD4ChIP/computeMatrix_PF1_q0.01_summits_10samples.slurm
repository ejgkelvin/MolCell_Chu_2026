#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-8:00
#SBATCH -n 10
#SBATCH --mem 20G
#SBATCH --job-name computeMatrix
#SBATCH -o %j.out
#SBATCH -e %j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

# -----------------------------
# computeMatrix on DU145 BRD4 ChIP .bw files
# Desired sample order: Veh, JQ1, Tegto, TegtoJQ1
# Samples (10 total):
#   Veh1_aln.bam.bw  Veh2_aln.bam.bw  Veh3_aln.bam.bw
#   JQ1_1.aln.bam.bw JQ1_2.aln.bam.bw
#   Tegto1_aln.bam.bw Tegto2_aln.bam.bw Tegto3_aln.bam.bw
#   TegtoJQ1_1.aln.bam.bw TegtoJQ1_2.aln.bam.bw
# -----------------------------

module load gcc/6.2.0
module load python/2.7.12
module load deeptools/2.5.3

set -euo pipefail

# ---- Inputs
REGIONS="PF1_q0.01_summits.bed"

# ---- Output
OUT_PREFIX="DU145_BRD4ChIP_PF1_q0.01_summits_2k"
OUT_MATRIX="./${OUT_PREFIX}_matrix.gz"
OUT_SORTED="./${OUT_PREFIX}_sortedRegions.bed"

# ---- Explicit sample list in REQUIRED order
SAMPLES=(
  "Veh1_aln.bam.bw"
  "Veh2_aln.bam.bw"
  "Veh3_aln.bam.bw"
  "JQ1_1.aln.bam.bw"
  "JQ1_2.aln.bam.bw"
  "Tegto1_aln.bam.bw"
  "Tegto2_aln.bam.bw"
  "Tegto3_aln.bam.bw"
  "TegtoJQ1_1.aln.bam.bw"
  "TegtoJQ1_2.aln.bam.bw"
)

# ---- QC: ensure all input files exist
echo "QC: checking input files..."
for f in "${SAMPLES[@]}"; do
  if [[ ! -s "$f" ]]; then
    echo "ERROR: missing or empty bigWig: $f" >&2
    exit 1
  fi
done
if [[ ! -s "$REGIONS" ]]; then
  echo "ERROR: missing or empty regions BED: $REGIONS" >&2
  exit 1
fi
echo "QC OK: found regions + ${#SAMPLES[@]} bigWigs."

# ---- Run computeMatrix (reference-point, centered, +/-2kb)
computeMatrix reference-point \
  --referencePoint center \
  -b 2000 -a 2000 \
  -R "$REGIONS" \
  -S "${SAMPLES[@]}" \
  --skipZeros \
  -o "$OUT_MATRIX" \
  --outFileSortedRegions "$OUT_SORTED"

echo "Done."
echo "Wrote matrix: $OUT_MATRIX"
echo "Wrote sorted regions: $OUT_SORTED"

