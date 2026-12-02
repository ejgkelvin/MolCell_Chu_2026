#!/bin/bash
#SBATCH -J MCF7_H3K9me3_mbw
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=12000
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
WORKDIR="${SLURM_SUBMIT_DIR}"

cd "${WORKDIR}"
mkdir -p logs 09_scatter_inputs qc

# --- activate deepTools reliably in batch ---
set +u
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate deeptools_env
set -u 2>/dev/null || true

echo "[INFO] PWD=$(pwd)"
echo "[INFO] PATH=$PATH"
echo "[INFO] multiBigwigSummary=$(command -v multiBigwigSummary || echo NOT_FOUND)"
if ! command -v multiBigwigSummary >/dev/null 2>&1; then
  echo "[ERROR] multiBigwigSummary not found after conda activate deeptools_env" >&2
  conda info --envs || true
  exit 127
fi
multiBigwigSummary --version || true

PEAK_BED="peaks/union/union_peaks.bed"
CHROMSIZES="qc/hg38.chrom.sizes.fromBAM.txt"

BW_Veh1="MCF7_Veh_H3K9me3_1_aln.bam.bw"
BW_Veh2="MCF7_Veh_H3K9me3_2_aln.bam.bw"
BW_Teg1="MCF7_Tegto_H3K9me3_1_aln.bam.bw"
BW_Teg2="MCF7_Tegto_H3K9me3_2_aln.bam.bw"

USE_FIXED_500BP=1
FLANK=250

OUTP="09_scatter_inputs/chipSignals_MCF7_H3K9me3_unionPeaks"
if [[ "${USE_FIXED_500BP}" -eq 1 ]]; then
  OUTP="${OUTP}_500bp"
else
  OUTP="${OUTP}_FULL"
fi

for f in "${PEAK_BED}" "${CHROMSIZES}" "${BW_Veh1}" "${BW_Veh2}" "${BW_Teg1}" "${BW_Teg2}"; do
  [[ -f "${f}" ]] || { echo "[ERROR] Missing: ${f}" >&2; exit 2; }
done

TMPBED="$(mktemp)"
echo "[INFO] building safe BED -> ${TMPBED}"

awk -v OFS="\t" -v F="${FLANK}" -v USE500="${USE_FIXED_500BP}" -v CS="${CHROMSIZES}" '
  BEGIN{
    while((getline < CS)>0){L[$1]=$2}
    close(CS)
    kept=0; dropped=0
  }
  ($1 in L) && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {
    chr=$1; s0=$2; e0=$3
    if(e0<=s0){dropped++; next}

    if(USE500==1){
      mid=int((s0+e0)/2)
      s=mid-F; if(s<0) s=0
      e=mid+F
    } else {
      s=s0; e=e0
    }

    if(e > L[chr]) e = L[chr]
    if(e<=s){dropped++; next}
    print chr,s,e
    kept++
  }
  END{ printf("[INFO] safe_bed kept=%d dropped=%d\n", kept, dropped) > "/dev/stderr" }' \
  "${PEAK_BED}" \
| LC_ALL=C sort -k1,1 -k2,2n > "${TMPBED}"

echo "[INFO] n_regions=$(wc -l < "${TMPBED}")"
head -n 5 "${TMPBED}" > qc/mbw.safe_bed.head5.txt

echo "[INFO] running multiBigwigSummary..."
multiBigwigSummary BED-file \
  --bwfiles "${BW_Veh1}" "${BW_Veh2}" "${BW_Teg1}" "${BW_Teg2}" \
  --BED "${TMPBED}" \
  --labels MCF7_Veh_1 MCF7_Veh_2 MCF7_Tegto_1 MCF7_Tegto_2 \
  --outFileName "${OUTP}.npz" \
  --outRawCounts "${OUTP}.tab"

rm -f "${TMPBED}"

echo "[OK] Wrote:"
echo "  ${OUTP}.tab"
echo "  ${OUTP}.npz"
