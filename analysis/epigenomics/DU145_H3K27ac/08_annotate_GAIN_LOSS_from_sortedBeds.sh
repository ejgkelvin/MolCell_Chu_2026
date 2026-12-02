#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# DU145 H3K27ac: annotate GAIN/LOSS regions (already computed)
# Inputs:
#   07_deeptools_GAIN/DU145_GAIN.sorted.bed
#   07_deeptools_LOSS/DU145_LOSS.sorted.bed
#   downstream/annotation_bedtools/tss.bed  (chr start end gene_id gene_name strand)
#
# Outputs:
#   08_peak_annotation/
#     tss.sorted.bed
#     GAIN.annot.tsv  LOSS.annot.tsv
#     GAIN.closestTSS.tsv LOSS.closestTSS.tsv
# ============================================================

PROM_BP=${PROM_BP:-2000}
OUTDIR=${OUTDIR:-"08_peak_annotation"}

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
BEDTOOLS_ENV="/home/cc452/.conda/envs/bedtools_env"

GAIN_BED_IN="07_deeptools_GAIN/DU145_GAIN.sorted.bed"
LOSS_BED_IN="07_deeptools_LOSS/DU145_LOSS.sorted.bed"
TSS_IN="downstream/annotation_bedtools/tss.bed"

mkdir -p "${OUTDIR}"

# -----------------------------
# Activate conda env
# -----------------------------
if [[ -f "${CONDA_BASE}/etc/profile.d/conda.sh" ]]; then
  # shellcheck disable=SC1091
  source "${CONDA_BASE}/etc/profile.d/conda.sh"
else
  echo "[ERROR] conda.sh not found at: ${CONDA_BASE}/etc/profile.d/conda.sh" >&2
  exit 1
fi
conda activate "${BEDTOOLS_ENV}"

echo "[INFO] bedtools: $(command -v bedtools)"
bedtools --version || true

echo "[INFO] Working dir: $(pwd)"
echo "[INFO] PROM_BP=${PROM_BP}"
echo "[INFO] OUTDIR=${OUTDIR}"

# -----------------------------
# Check inputs
# -----------------------------
for f in "${GAIN_BED_IN}" "${LOSS_BED_IN}" "${TSS_IN}"; do
  if [[ ! -f "${f}" ]]; then
    echo "[ERROR] Missing: ${f}" >&2
    exit 1
  fi
done
echo "[OK] GAIN_BED_IN=${GAIN_BED_IN}"
echo "[OK] LOSS_BED_IN=${LOSS_BED_IN}"
echo "[OK] TSS_IN=${TSS_IN}"

# -----------------------------
# Prepare sorted TSS bed (keep first 6 cols)
# -----------------------------
TSS_SORT="${OUTDIR}/tss.sorted.bed"
awk 'BEGIN{OFS="\t"} NF>=6 {print $1,$2,$3,$4,$5,$6}' "${TSS_IN}" \
| LC_ALL=C sort -k1,1 -k2,2n > "${TSS_SORT}"
echo "[OK] Wrote ${TSS_SORT}"

# -----------------------------
# Prepare clean BED3 for peaks (keep chr/start/end) and sort
# (even if input has extra cols, we standardize)
# -----------------------------
prep_bed3_sorted () {
  local IN="$1"
  local OUT="$2"
  awk 'BEGIN{OFS="\t"} $1 ~ /^chr/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {print $1,$2,$3}' "${IN}" \
  | LC_ALL=C sort -k1,1 -k2,2n > "${OUT}"
}

GAIN_BED3="${OUTDIR}/GAIN.bed"
LOSS_BED3="${OUTDIR}/LOSS.bed"
prep_bed3_sorted "${GAIN_BED_IN}" "${GAIN_BED3}"
prep_bed3_sorted "${LOSS_BED_IN}" "${LOSS_BED3}"
echo "[OK] Wrote ${GAIN_BED3}"
echo "[OK] Wrote ${LOSS_BED3}"

# -----------------------------
# Annotate with bedtools closest -D a
# Output schema:
# peak_chr peak_start peak_end tss_chr tss_start tss_end gene_id gene_name strand dist_to_tss region_class
# -----------------------------
annot_one () {
  local BED3="$1"
  local PREFIX="$2"

  local OUT_CLOSE="${OUTDIR}/${PREFIX}.closestTSS.tsv"
  local OUT_ANN="${OUTDIR}/${PREFIX}.annot.tsv"

  bedtools closest -a "${BED3}" -b "${TSS_SORT}" -D a > "${OUT_CLOSE}"

  awk -v OFS="\t" -v P="${PROM_BP}" '
    BEGIN{
      print "peak_chr","peak_start","peak_end",
            "tss_chr","tss_start","tss_end","gene_id","gene_name","strand",
            "dist_to_tss","region_class"
    }
    {
      dist=$(NF);
      cls = (dist >= -P && dist <= P) ? "PROMOTER" : "DISTAL";
      print $1,$2,$3,$4,$5,$6,$7,$8,$9,dist,cls
    }
  ' "${OUT_CLOSE}" > "${OUT_ANN}"

  echo "[OK] Wrote ${OUT_ANN}"
}

annot_one "${GAIN_BED3}" "GAIN"
annot_one "${LOSS_BED3}" "LOSS"

echo ""
echo "[NEXT]"
echo "  conda activate /home/cc452/.conda/envs/rplot_env"
echo "  Rscript 09_summarize_GAIN_LOSS_annotation.R ${OUTDIR}"

