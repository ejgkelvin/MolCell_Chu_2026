#!/bin/bash
set -eo pipefail

PEAK_BED="$1"
MARK="$2"
PROM="$3"
OUTDIR="$4"

mkdir -p "${OUTDIR}"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

command -v bedtools >/dev/null 2>&1 || { echo "[ERROR] bedtools not found in PATH"; exit 1; }

TSS="${OUTDIR}/tss.bed"
[[ -s "${TSS}" ]] || { echo "[ERROR] Missing TSS bed: ${TSS}"; exit 1; }
[[ -s "${PEAK_BED}" ]] || { echo "[ERROR] Missing peak bed: ${PEAK_BED}"; exit 1; }

TMPA=$(mktemp)
TMPA2=$(mktemp)
TMPB=$(mktemp)
TMPB2=$(mktemp)

# Clean PEAK_BED into BED3 (skip header; enforce integer coords) then sort
awk 'BEGIN{OFS="\t"}
     NF>=3 && $1 ~ /^chr/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {print $1,$2,$3}' \
  "${PEAK_BED}" > "${TMPA}"
LC_ALL=C sort -k1,1 -k2,2n "${TMPA}" > "${TMPA2}"

# Keep first 6 cols of TSS (chr start end gene_id gene_name strand) then sort
awk 'BEGIN{OFS="\t"} NF>=6 {print $1,$2,$3,$4,$5,$6}' "${TSS}" > "${TMPB}"
LC_ALL=C sort -k1,1 -k2,2n "${TMPB}" > "${TMPB2}"

base=$(basename "${PEAK_BED}" .bed)
out_tsv="${OUTDIR}/${MARK}.${base}.annot.tsv"

bedtools closest -a "${TMPA2}" -b "${TMPB2}" -D a \
| awk -v OFS="\t" -v P="${PROM}" '
  {
    dist=$(NF);
    promoter = (dist >= -P && dist <= P) ? "PROMOTER" : "DISTAL";
    print $1,$2,$3,$7,$8,$9,dist,promoter
  }' > "${out_tsv}"

rm -f "${TMPA}" "${TMPA2}" "${TMPB}" "${TMPB2}"
echo "[OK] ${out_tsv}"
