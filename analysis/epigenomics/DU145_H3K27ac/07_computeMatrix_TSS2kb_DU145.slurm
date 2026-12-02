#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-04:00
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH --job-name DU145_H3K27ac_TSS2kb
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err

set -euo pipefail
echo "[INFO] START: $(date)  host=$(hostname)  pwd=$(pwd)"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

THREADS=${SLURM_CPUS_PER_TASK:-8}

BW_DIR=03_bigwig
OUT=07_TSS2kb
mkdir -p "${OUT}"

TSS_BED=downstream/annotation_bedtools/tss.bed
[[ -s "${TSS_BED}" ]] || { echo "[ERROR] Missing TSS bed: ${TSS_BED}" >&2; exit 2; }
echo "[INFO] TSS bed OK: ${TSS_BED} (n=$(wc -l < "${TSS_BED}"))"

BW_V1=${BW_DIR}/DU145_Veh_1.CPM.bw
BW_V2=${BW_DIR}/DU145_Veh_2.CPM.bw
BW_V3=${BW_DIR}/DU145_Veh_3.CPM.bw
BW_T1=${BW_DIR}/DU145_Tegto_1.CPM.bw
BW_T2=${BW_DIR}/DU145_Tegto_2.CPM.bw
BW_T3=${BW_DIR}/DU145_Tegto_3.CPM.bw

for x in "$BW_V1" "$BW_V2" "$BW_V3" "$BW_T1" "$BW_T2" "$BW_T3"; do
  [[ -s "$x" ]] || { echo "[ERROR] Missing bigWig: $x" >&2; exit 3; }
done

computeMatrix reference-point \
  --referencePoint TSS \
  -b 2000 -a 2000 \
  --binSize 25 \
  --sortRegions descend --sortUsing mean \
  --missingDataAsZero \
  -p "${THREADS}" \
  -R "${TSS_BED}" \
  -S "$BW_V1" "$BW_V2" "$BW_V3" "$BW_T1" "$BW_T2" "$BW_T3" \
  --samplesLabel Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3 \
  -o ${OUT}/DU145_TSS2kb.matrix.gz \
  --outFileNameMatrix ${OUT}/DU145_TSS2kb.matrix.tab \
  --outFileSortedRegions ${OUT}/DU145_TSS2kb.sortedRegions.bed

plotHeatmap -m ${OUT}/DU145_TSS2kb.matrix.gz \
  -out ${OUT}/DU145_TSS2kb.heatmap.pdf \
  --zMax 50

plotProfile -m ${OUT}/DU145_TSS2kb.matrix.gz \
  -out ${OUT}/DU145_TSS2kb.profile.pdf

echo "[OK] Done: $(date)"
