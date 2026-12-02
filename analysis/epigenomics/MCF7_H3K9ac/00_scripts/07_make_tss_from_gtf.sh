#!/bin/bash
set -eo pipefail

GTF="$1"
OUTDIR="$2"
UNION_BED="${3:-06_union_counts/union_peaks.bed}"

mkdir -p "${OUTDIR}"

PY=00_scripts/make_tss_from_gtf.py
[[ -s "${PY}" ]] || { echo "[ERROR] Missing ${PY}" >&2; exit 1; }
[[ -s "${GTF}" ]] || { echo "[ERROR] Missing GTF: ${GTF}" >&2; exit 1; }
[[ -s "${UNION_BED}" ]] || { echo "[ERROR] Missing union peaks bed: ${UNION_BED}" >&2; exit 1; }

# Build contig list from union peaks bed (1st column)
CONTIGS="${OUTDIR}/contigs.txt"
cut -f1 "${UNION_BED}" | sort -u > "${CONTIGS}"

OUT_GENE="${OUTDIR}/gene_table.tsv"
OUT_TSS="${OUTDIR}/tss.bed"

echo "[INFO] Using contigs: ${CONTIGS}  (n=$(wc -l < "${CONTIGS}"))"
python "${PY}" "${GTF}" "${CONTIGS}" "${OUT_GENE}" "${OUT_TSS}"

[[ -s "${OUT_TSS}" ]] || { echo "[ERROR] Failed to create ${OUT_TSS}" >&2; exit 1; }
echo "[OK] ${OUT_TSS}"
echo "[OK] ${OUT_GENE}"
