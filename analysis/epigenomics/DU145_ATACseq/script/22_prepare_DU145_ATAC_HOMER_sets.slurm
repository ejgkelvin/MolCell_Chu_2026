#!/bin/bash
#SBATCH -J DU145_ATAC_HOMERprep
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=12G
#SBATCH -t 0-03:00
#SBATCH -o 09_logs/DU145_ATAC_HOMERprep.%j.out
#SBATCH -e 09_logs/DU145_ATAC_HOMERprep.%j.err

set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

cd "${SLURM_SUBMIT_DIR}"

OUTDIR=19_HOMER_ATAC
mkdir -p "${OUTDIR}"

UNIVERSE=05_union/DU145_ATAC_unionPeaks.bed
UPBED=11_signal_defined_from_mBW/DU145_ATAC_Tegto_signal_defined_UP.bed
DOWNBED=11_signal_defined_from_mBW/DU145_ATAC_Tegto_signal_defined_DOWN.bed
PROMOTER=10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed
INTRAGENIC=13_signal_defined_annotation/intragenic_excl_promoter.bed

for f in "${UNIVERSE}" "${UPBED}" "${DOWNBED}" "${PROMOTER}" "${INTRAGENIC}"; do
  [[ -f "${f}" ]] || { echo "Missing ${f}" >&2; exit 1; }
done

sort -k1,1 -k2,2n "${UNIVERSE}"   | uniq > "${OUTDIR}/universe.sorted.bed"
sort -k1,1 -k2,2n "${UPBED}"      | uniq > "${OUTDIR}/up.sorted.bed"
sort -k1,1 -k2,2n "${DOWNBED}"    | uniq > "${OUTDIR}/down.sorted.bed"
sort -k1,1 -k2,2n "${PROMOTER}"   | uniq > "${OUTDIR}/promoter.sorted.bed"
sort -k1,1 -k2,2n "${INTRAGENIC}" | uniq > "${OUTDIR}/intragenic.sorted.bed"

# promoter universe
bedtools intersect -u \
  -a "${OUTDIR}/universe.sorted.bed" \
  -b "${OUTDIR}/promoter.sorted.bed" \
  > "${OUTDIR}/universe.promoter.bed"

# intragenic universe
bedtools intersect -u \
  -a "${OUTDIR}/universe.sorted.bed" \
  -b "${OUTDIR}/intragenic.sorted.bed" \
  > "${OUTDIR}/universe.intragenic.bed"

# promoter GAIN foreground
bedtools intersect -u \
  -a "${OUTDIR}/up.sorted.bed" \
  -b "${OUTDIR}/promoter.sorted.bed" \
  > "${OUTDIR}/DU145_ATAC_Tegto_GAIN_promoter.foreground.bed"

# promoter LOSS foreground
bedtools intersect -u \
  -a "${OUTDIR}/down.sorted.bed" \
  -b "${OUTDIR}/promoter.sorted.bed" \
  > "${OUTDIR}/DU145_ATAC_Tegto_LOSS_promoter.foreground.bed"

# intragenic GAIN foreground
bedtools intersect -u \
  -a "${OUTDIR}/up.sorted.bed" \
  -b "${OUTDIR}/intragenic.sorted.bed" \
  > "${OUTDIR}/DU145_ATAC_Tegto_GAIN_intragenic.foreground.bed"

# matched backgrounds = same universe minus foreground
bedtools subtract \
  -a "${OUTDIR}/universe.promoter.bed" \
  -b "${OUTDIR}/DU145_ATAC_Tegto_GAIN_promoter.foreground.bed" \
  > "${OUTDIR}/DU145_ATAC_Tegto_GAIN_promoter.background.bed"

bedtools subtract \
  -a "${OUTDIR}/universe.promoter.bed" \
  -b "${OUTDIR}/DU145_ATAC_Tegto_LOSS_promoter.foreground.bed" \
  > "${OUTDIR}/DU145_ATAC_Tegto_LOSS_promoter.background.bed"

bedtools subtract \
  -a "${OUTDIR}/universe.intragenic.bed" \
  -b "${OUTDIR}/DU145_ATAC_Tegto_GAIN_intragenic.foreground.bed" \
  > "${OUTDIR}/DU145_ATAC_Tegto_GAIN_intragenic.background.bed"

echo "Prepared motif BED sets:"
wc -l "${OUTDIR}"/*.foreground.bed "${OUTDIR}"/*.background.bed
