#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-4:00
#SBATCH --mem=16G
#SBATCH -c 4
#SBATCH -J MCF7_acpk_acme3
#SBATCH -o logs/MCF7_acpk_acme3_%j.out
#SBATCH -e logs/MCF7_acpk_acme3_%j.err

set -eo pipefail

mkdir -p logs
mkdir -p 09_scatter_inputs

source ~/.bashrc
set +u
conda activate deeptools_env
set -u

BED="counts/H3K27ac_union_peaks.bed"
AC_BW_DIR="03_bigwig"
ME3_BW_DIR="../MCF7_H3K27me3/bigwig_CPM"

multiBigwigSummary BED-file \
  --BED "${BED}" \
  --bwfiles \
    "${AC_BW_DIR}/MCF7_Veh_1.CPM.bw" \
    "${AC_BW_DIR}/MCF7_Veh_2.CPM.bw" \
    "${AC_BW_DIR}/MCF7_Veh_3.CPM.bw" \
    "${AC_BW_DIR}/MCF7_Tegto_1.CPM.bw" \
    "${AC_BW_DIR}/MCF7_Tegto_2.CPM.bw" \
    "${AC_BW_DIR}/MCF7_Tegto_3.CPM.bw" \
    "${ME3_BW_DIR}/MCF7_Veh_H3K27me3_1_aln.CPM.bw" \
    "${ME3_BW_DIR}/MCF7_Veh_H3K27me3_2_aln.CPM.bw" \
    "${ME3_BW_DIR}/MCF7_Tegto_H3K27me3_1_aln.CPM.bw" \
    "${ME3_BW_DIR}/MCF7_Tegto_H3K27me3_2_aln.CPM.bw" \
  --labels \
    MCF7_Veh_H3K27ac_1 \
    MCF7_Veh_H3K27ac_2 \
    MCF7_Veh_H3K27ac_3 \
    MCF7_Tegto_H3K27ac_1 \
    MCF7_Tegto_H3K27ac_2 \
    MCF7_Tegto_H3K27ac_3 \
    MCF7_Veh_H3K27me3_1 \
    MCF7_Veh_H3K27me3_2 \
    MCF7_Tegto_H3K27me3_1 \
    MCF7_Tegto_H3K27me3_2 \
  --outRawCounts 09_scatter_inputs/MCF7_H3K27acPeaks_H3K27ac_vs_H3K27me3_multiBWSummary.tab \
  -out 09_scatter_inputs/MCF7_H3K27acPeaks_H3K27ac_vs_H3K27me3_multiBWSummary.npz \
  -p 4

echo "Done."
echo "Output table:"
echo "09_scatter_inputs/MCF7_H3K27acPeaks_H3K27ac_vs_H3K27me3_multiBWSummary.tab"
