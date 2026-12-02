#!/bin/bash
#SBATCH -J DU145_ATAC_allTSS
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=24G
#SBATCH -t 0-06:00
#SBATCH -o 09_logs/DU145_ATAC_allTSS.%j.out
#SBATCH -e 09_logs/DU145_ATAC_allTSS.%j.err

set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

cd "${SLURM_SUBMIT_DIR}"

mkdir -p 08_tss

BW1=03_bw/DU145DMSO1_aln.tn5shift.CPM.bw
BW2=03_bw/DU145DMSO2_aln.tn5shift.CPM.bw
BW3=03_bw/DU145DMSO3_aln.tn5shift.CPM.bw
BW4=03_bw/DU145PF1_aln.tn5shift.CPM.bw
BW5=03_bw/DU145PF2_aln.tn5shift.CPM.bw
BW6=03_bw/DU145PF3_aln.tn5shift.CPM.bw

TSS_BED=10_anno/hg38.v32.TSS.transcripts.1bp.canon.bed

if [[ ! -f "${TSS_BED}" ]]; then
  echo "ERROR: missing TSS BED: ${TSS_BED}" >&2
  exit 1
fi

for f in "${BW1}" "${BW2}" "${BW3}" "${BW4}" "${BW5}" "${BW6}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: missing bigWig: ${f}" >&2
    exit 1
  fi
done

computeMatrix reference-point \
  --referencePoint TSS \
  -R "${TSS_BED}" \
  -S "${BW1}" "${BW2}" "${BW3}" "${BW4}" "${BW5}" "${BW6}" \
  -b 2000 \
  -a 2000 \
  --binSize 50 \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  -p 4 \
  -o 08_tss/DU145_ATAC_allTSS.matrix.gz \
  --outFileSortedRegions 08_tss/DU145_ATAC_allTSS.sorted_regions.bed

echo "Done:"
ls -lh 08_tss/DU145_ATAC_allTSS.matrix.gz 08_tss/DU145_ATAC_allTSS.sorted_regions.bed
