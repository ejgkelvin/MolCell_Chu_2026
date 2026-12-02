#!/usr/bin/env bash
set -euo pipefail

# Usage: 07_annotate_peaks_to_tss.sh <PEAK_BED> <MARK> [PROM_WIN]
PEAK_BED=${1:?}
MARK=${2:?}
PROM_WIN=${3:-2000}
OUTDIR=downstream/annotation_bedtools

mkdir -p "$OUTDIR"

tmp_peaks=$(mktemp)
awk -v OFS="\t" '{
  if (NF < 4) {print $1,$2,$3,("peak_"NR)}
  else {print $1,$2,$3,$4}
}' "$PEAK_BED" | sort -k1,1 -k2,2n > "$tmp_peaks"

bedtools closest -a "$tmp_peaks" -b "$OUTDIR/tss.bed" -D a \
| awk -v OFS="\t" -v PROM="$PROM_WIN" '{
    peak_id=$4; peak_chr=$1; peak_start=$2; peak_end=$3;
    gene_id=$8; gene_name=$9; strand=$10;
    dist=$11;
    peak_center = int(($2+$3)/2);
    tss_pos = $7;
    signed = peak_center - tss_pos;
    prom = (signed >= -PROM && signed <= PROM) ? "Yes" : "No";
    print peak_id,peak_chr,peak_start,peak_end,peak_center,gene_id,gene_name,strand,tss_pos,signed,dist,prom
}' > "$OUTDIR/${MARK}.$(basename "$PEAK_BED").closestTSS.annot.tsv"

rm -f "$tmp_peaks"
echo "[OK] $OUTDIR/${MARK}.$(basename "$PEAK_BED").closestTSS.annot.tsv"
