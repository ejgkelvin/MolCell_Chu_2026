#!/usr/bin/env bash
set -euo pipefail

# Usage: 07_make_tss_from_gtf.sh <GTF> <PEAK_BED> [OUTDIR]
GTF=${1:?}
PEAK_BED=${2:?}
OUTDIR=${3:-downstream/annotation_bedtools}

mkdir -p "$OUTDIR"

cut -f1 "$PEAK_BED" | sort -u > "$OUTDIR/peaks.contigs.txt"

python3 scripts/make_tss_from_gtf.py \
  "$GTF" \
  "$OUTDIR/peaks.contigs.txt" \
  "$OUTDIR/gene_table.tsv" \
  "$OUTDIR/tss.bed"

sort -k1,1 -k2,2n "$OUTDIR/tss.bed" > "$OUTDIR/tss.sorted.bed"
mv "$OUTDIR/tss.sorted.bed" "$OUTDIR/tss.bed"

echo "[OK] $OUTDIR/gene_table.tsv"
echo "[OK] $OUTDIR/tss.bed"
