#!/bin/bash
set -euo pipefail

cd /home/cc452/sicinskilab/cc452/DU145_H3K27ac

OUTDIR="08_peak_annotation_signal"
mkdir -p "${OUTDIR}/summary"

TSS_BED_IN="08_peak_annotation/tss.sorted.bed"

GAIN_SORTED="07_deeptools_GAIN_signal/DU145_GAIN_signal.sorted.bed"
LOSS_SORTED="07_deeptools_LOSS_signal/DU145_LOSS_signal.sorted.bed"

GAIN_BED_RAW="${OUTDIR}/GAIN_signal.raw.bed"
LOSS_BED_RAW="${OUTDIR}/LOSS_signal.raw.bed"

GAIN_BED="${OUTDIR}/GAIN_signal.bed"
LOSS_BED="${OUTDIR}/LOSS_signal.bed"
TSS_BED="${OUTDIR}/tss.resorted.bed"

cut -f1-3 "${GAIN_SORTED}" > "${GAIN_BED_RAW}"
cut -f1-3 "${LOSS_SORTED}" > "${LOSS_BED_RAW}"

sort -k1,1 -k2,2n "${TSS_BED_IN}"   > "${TSS_BED}"
sort -k1,1 -k2,2n "${GAIN_BED_RAW}" > "${GAIN_BED}"
sort -k1,1 -k2,2n "${LOSS_BED_RAW}" > "${LOSS_BED}"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

bedtools closest -a "${GAIN_BED}" -b "${TSS_BED}" -d > "${OUTDIR}/GAIN_signal.closestTSS.tsv"
bedtools closest -a "${LOSS_BED}" -b "${TSS_BED}" -d > "${OUTDIR}/LOSS_signal.closestTSS.tsv"

python <<'PY'
import csv
from pathlib import Path
from collections import Counter, defaultdict

outdir = Path("08_peak_annotation_signal")

def parse_closest(infile, outfile):
    region_counter = Counter()
    gene_region_counter = defaultdict(int)

    with open(infile, "r", newline="") as fin, open(outfile, "w", newline="") as fout:
        reader = csv.reader(fin, delimiter="\t")
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(["chr", "start", "end", "nearest_gene", "dist_to_tss", "abs_dist_to_tss", "region_class"])

        for row in reader:
            if not row:
                continue

            n = len(row)
            chr_ = row[0]
            start = row[1]
            end = row[2]
            nearest_gene = row[6] if n >= 8 else row[-2]
            dist_raw = row[-1]

            try:
                dist = int(float(dist_raw))
                abs_dist = abs(dist)
            except:
                dist = ""
                abs_dist = ""
            region_class = "PROMOTER" if abs_dist != "" and abs_dist <= 2000 else "DISTAL"

            writer.writerow([chr_, start, end, nearest_gene, dist, abs_dist, region_class])

            region_counter[region_class] += 1
            gene_region_counter[(nearest_gene, region_class)] += 1

    return region_counter, gene_region_counter

all_region_counts = []
for tag in ["GAIN_signal", "LOSS_signal"]:
    infile = outdir / f"{tag}.closestTSS.tsv"
    outfile = outdir / f"{tag}.annot.tsv"
    region_counter, gene_region_counter = parse_closest(infile, outfile)

    for rc, n in region_counter.items():
        all_region_counts.append((tag, rc, n))

    topfile = outdir / "summary" / f"{tag}_nearestGenes_byPeakCount.tsv"
    with open(topfile, "w", newline="") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(["nearest_gene", "region_class", "n_peaks"])
        for (gene, rc), n in sorted(gene_region_counter.items(), key=lambda x: (-x[1], x[0][0], x[0][1])):
            writer.writerow([gene, rc, n])

summary_file = outdir / "summary" / "DU145_GAIN_LOSS_signal_regionclass_summary.tsv"
with open(summary_file, "w", newline="") as fout:
    writer = csv.writer(fout, delimiter="\t")
    writer.writerow(["set", "region_class", "n"])
    for row in all_region_counts:
        writer.writerow(row)
PY

echo "Done."
echo "Outputs:"
echo "  ${OUTDIR}/GAIN_signal.annot.tsv"
echo "  ${OUTDIR}/LOSS_signal.annot.tsv"
echo "  ${OUTDIR}/summary/DU145_GAIN_LOSS_signal_regionclass_summary.tsv"
