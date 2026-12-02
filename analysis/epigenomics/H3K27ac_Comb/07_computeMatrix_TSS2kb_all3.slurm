#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-06:00
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH --job-name H3K27ac_TSS2kb_all3
#SBATCH -o logs/%j.TSS2kb_all3.out
#SBATCH -e logs/%j.TSS2kb_all3.err

set -euo pipefail
mkdir -p logs 07_TSS2kb_all3

echo "[INFO] START: $(date)  host=$(hostname)  pwd=$(pwd)"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

THREADS=${SLURM_CPUS_PER_TASK:-8}
OUT=07_TSS2kb_all3

# Same hg38 TSS bed for all cell lines
TSS_BED=~/sicinskilab/cc452/MCF7_H3K27ac/downstream/annotation_bedtools/tss.bed
[[ -s "${TSS_BED}" ]] || { echo "[ERROR] Missing TSS bed: ${TSS_BED}" >&2; exit 2; }
echo "[INFO] TSS bed: ${TSS_BED} (n=$(wc -l < "${TSS_BED}"))"

run_one () {
  local cell="$1"; shift
  local nsamp="$1"; shift
  local labels=("$1"); shift   # placeholder, not used
  # remaining args are: bw1 bw2 ... bwn  then sampleLabel1 ... sampleLabeln
}

run_matrix () {
  local cell="$1"
  local n="$2"

  shift 2
  # next n args are bigWig paths
  local bws=()
  for i in $(seq 1 "$n"); do bws+=("$1"); shift; done

  # next n args are sample labels
  local labs=()
  for i in $(seq 1 "$n"); do labs+=("$1"); shift; done

  echo "[INFO] ------------------------------------------------------------"
  echo "[INFO] computeMatrix: ${cell} (nSamples=${n})"
  for bw in "${bws[@]}"; do
    [[ -s "${bw}" ]] || { echo "[ERROR] Missing bigWig: ${bw}" >&2; exit 3; }
  done
  echo "[INFO] bigWigs OK."

  computeMatrix reference-point \
    --referencePoint TSS \
    -b 2000 -a 2000 \
    --binSize 25 \
    --sortRegions descend --sortUsing mean \
    --missingDataAsZero \
    -p "${THREADS}" \
    -R "${TSS_BED}" \
    -S "${bws[@]}" \
    --samplesLabel "${labs[@]}" \
    -o ${OUT}/${cell}_TSS2kb.matrix.gz \
    --outFileNameMatrix ${OUT}/${cell}_TSS2kb.matrix.tab \
    --outFileSortedRegions ${OUT}/${cell}_TSS2kb.sortedRegions.bed

  plotHeatmap -m ${OUT}/${cell}_TSS2kb.matrix.gz \
    -out ${OUT}/${cell}_TSS2kb.heatmap.pdf \
    --zMax 50

  plotProfile -m ${OUT}/${cell}_TSS2kb.matrix.gz \
    -out ${OUT}/${cell}_TSS2kb.profile.pdf

  echo "[OK] ${cell} done."
}

# -------------------------
# MCF7 (3 Veh + 3 Tegto)
# -------------------------
run_matrix "MCF7" 6 \
  ~/sicinskilab/cc452/MCF7_H3K27ac/03_bigwig/MCF7_Veh_1.CPM.bw \
  ~/sicinskilab/cc452/MCF7_H3K27ac/03_bigwig/MCF7_Veh_2.CPM.bw \
  ~/sicinskilab/cc452/MCF7_H3K27ac/03_bigwig/MCF7_Veh_3.CPM.bw \
  ~/sicinskilab/cc452/MCF7_H3K27ac/03_bigwig/MCF7_Tegto_1.CPM.bw \
  ~/sicinskilab/cc452/MCF7_H3K27ac/03_bigwig/MCF7_Tegto_2.CPM.bw \
  ~/sicinskilab/cc452/MCF7_H3K27ac/03_bigwig/MCF7_Tegto_3.CPM.bw \
  Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3

# -------------------------
# DU145 (3 Veh + 3 Tegto)
# -------------------------
run_matrix "DU145" 6 \
  ~/sicinskilab/cc452/DU145_H3K27ac/03_bigwig/DU145_Veh_1.CPM.bw \
  ~/sicinskilab/cc452/DU145_H3K27ac/03_bigwig/DU145_Veh_2.CPM.bw \
  ~/sicinskilab/cc452/DU145_H3K27ac/03_bigwig/DU145_Veh_3.CPM.bw \
  ~/sicinskilab/cc452/DU145_H3K27ac/03_bigwig/DU145_Tegto_1.CPM.bw \
  ~/sicinskilab/cc452/DU145_H3K27ac/03_bigwig/DU145_Tegto_2.CPM.bw \
  ~/sicinskilab/cc452/DU145_H3K27ac/03_bigwig/DU145_Tegto_3.CPM.bw \
  Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3

# -------------------------
# MB468 (2 Veh + 2 Tegto)
# -------------------------
run_matrix "MB468" 4 \
  ~/sicinskilab/cc452/MB468_H3K27ac/03_bigwig/MB468_Veh_1.CPM.bw \
  ~/sicinskilab/cc452/MB468_H3K27ac/03_bigwig/MB468_Veh_2.CPM.bw \
  ~/sicinskilab/cc452/MB468_H3K27ac/03_bigwig/MB468_Tegto_1.CPM.bw \
  ~/sicinskilab/cc452/MB468_H3K27ac/03_bigwig/MB468_Tegto_2.CPM.bw \
  Veh_1 Veh_2 Tegto_1 Tegto_2

echo "[OK] ALL DONE: $(date)"
