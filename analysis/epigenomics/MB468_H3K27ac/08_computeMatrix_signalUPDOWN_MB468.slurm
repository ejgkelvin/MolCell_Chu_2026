#!/bin/bash
#SBATCH -J MB468_sigUPDN
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=16000
#SBATCH -t 04:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
DEEPTOOLS_ENV="/home/cc452/.conda/envs/deeptools_env"

WORKDIR="/home/cc452/sicinskilab/cc452/MB468_H3K27ac"
cd "${WORKDIR}"

mkdir -p logs \
         08_signal_defined_regions/UP \
         08_signal_defined_regions/DOWN

source "${CONDA_BASE}/etc/profile.d/conda.sh"
set +u
conda activate "${DEEPTOOLS_ENV}"
set -u

BW1="03_bigwig/MB468_Veh_1.CPM.bw"
BW2="03_bigwig/MB468_Veh_2.CPM.bw"
BW3="03_bigwig/MB468_Tegto_1.CPM.bw"
BW4="03_bigwig/MB468_Tegto_2.CPM.bw"

UPBED="08_signal_defined_regions/MB468_H3K27ac_signalUP_rawP0.05_500bp.bed"
DOWNBED="08_signal_defined_regions/MB468_H3K27ac_signalDOWN_rawP0.05_500bp.bed"

for f in "${BW1}" "${BW2}" "${BW3}" "${BW4}" "${UPBED}" "${DOWNBED}"; do
  [[ -s "${f}" ]] || { echo "[ERROR] Missing file: ${f}" >&2; exit 1; }
done

echo "[INFO] n_UP   = $(wc -l < "${UPBED}")"
echo "[INFO] n_DOWN = $(wc -l < "${DOWNBED}")"

BEFORE=3000
AFTER=3000
BINSIZE=50

# =========================
# UP regions
# =========================
computeMatrix reference-point \
  --referencePoint center \
  -b ${BEFORE} -a ${AFTER} \
  --binSize ${BINSIZE} \
  --skipZeros \
  -R "${UPBED}" \
  -S "${BW1}" "${BW2}" "${BW3}" "${BW4}" \
  --samplesLabel MB468_Veh_1 MB468_Veh_2 MB468_Tegto_1 MB468_Tegto_2 \
  -o 08_signal_defined_regions/UP/MB468_signalUP_all4.matrix.gz \
  --outFileNameMatrix 08_signal_defined_regions/UP/MB468_signalUP_all4.matrix.tab \
  --outFileSortedRegions 08_signal_defined_regions/UP/MB468_signalUP_all4.sortedRegions.bed

plotProfile \
  -m 08_signal_defined_regions/UP/MB468_signalUP_all4.matrix.gz \
  --perGroup \
  --plotType lines \
  --averageType mean \
  --plotHeight 4 \
  --plotWidth 5 \
  --legendLocation upper-right \
  --yAxisLabel "H3K27ac CPM" \
  --regionsLabel "Signal UP regions" \
  --startLabel "-3 kb" \
  --endLabel "+3 kb" \
  -out 08_signal_defined_regions/UP/MB468_signalUP_all4.profile.pdf

plotHeatmap \
  -m 08_signal_defined_regions/UP/MB468_signalUP_all4.matrix.gz \
  --sortRegions descend \
  --sortUsing mean \
  --whatToShow 'heatmap and colorbar' \
  --heatmapHeight 8 \
  --heatmapWidth 5 \
  --xAxisLabel "" \
  --yAxisLabel "Signal UP regions" \
  --regionsLabel "Signal UP" \
  --samplesLabel MB468_Veh_1 MB468_Veh_2 MB468_Tegto_1 MB468_Tegto_2 \
  --legendLocation upper-right \
  -out 08_signal_defined_regions/UP/MB468_signalUP_all4.heatmap.pdf

# =========================
# DOWN regions
# =========================
computeMatrix reference-point \
  --referencePoint center \
  -b ${BEFORE} -a ${AFTER} \
  --binSize ${BINSIZE} \
  --skipZeros \
  -R "${DOWNBED}" \
  -S "${BW1}" "${BW2}" "${BW3}" "${BW4}" \
  --samplesLabel MB468_Veh_1 MB468_Veh_2 MB468_Tegto_1 MB468_Tegto_2 \
  -o 08_signal_defined_regions/DOWN/MB468_signalDOWN_all4.matrix.gz \
  --outFileNameMatrix 08_signal_defined_regions/DOWN/MB468_signalDOWN_all4.matrix.tab \
  --outFileSortedRegions 08_signal_defined_regions/DOWN/MB468_signalDOWN_all4.sortedRegions.bed

plotProfile \
  -m 08_signal_defined_regions/DOWN/MB468_signalDOWN_all4.matrix.gz \
  --perGroup \
  --plotType lines \
  --averageType mean \
  --plotHeight 4 \
  --plotWidth 5 \
  --legendLocation upper-right \
  --yAxisLabel "H3K27ac CPM" \
  --regionsLabel "Signal DOWN regions" \
  --startLabel "-3 kb" \
  --endLabel "+3 kb" \
  -out 08_signal_defined_regions/DOWN/MB468_signalDOWN_all4.profile.pdf

plotHeatmap \
  -m 08_signal_defined_regions/DOWN/MB468_signalDOWN_all4.matrix.gz \
  --sortRegions ascend \
  --sortUsing mean \
  --whatToShow 'heatmap and colorbar' \
  --heatmapHeight 8 \
  --heatmapWidth 5 \
  --xAxisLabel "" \
  --yAxisLabel "Signal DOWN regions" \
  --regionsLabel "Signal DOWN" \
  --samplesLabel MB468_Veh_1 MB468_Veh_2 MB468_Tegto_1 MB468_Tegto_2 \
  --legendLocation upper-right \
  -out 08_signal_defined_regions/DOWN/MB468_signalDOWN_all4.heatmap.pdf

echo "[OK] Finished computeMatrix/plotProfile/plotHeatmap for UP and DOWN"
