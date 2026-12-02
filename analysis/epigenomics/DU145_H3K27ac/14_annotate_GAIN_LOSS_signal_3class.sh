#!/bin/bash
set -euo pipefail

cd /home/cc452/sicinskilab/cc452/DU145_H3K27ac

OUTDIR="08_peak_annotation_signal_3class"
mkdir -p "${OUTDIR}/summary"

# Use the same GTF convention as your other pipelines
GTF="/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"

GAIN_BED="08_peak_annotation_signal/GAIN_signal.bed"
LOSS_BED="08_peak_annotation_signal/LOSS_signal.bed"

PROMOTER_BED="${OUTDIR}/promoters_2kb_merged.bed"
GENEBODY_BED="${OUTDIR}/geneBodies_merged.bed"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

# -----------------------------
# Build merged promoter BED
# promoter = TSS +/- 2 kb
# -----------------------------
awk 'BEGIN{FS=OFS="\t"}
$3=="gene"{
  chr=$1; start=$4; end=$5; strand=$7;
  if (strand=="+") {
    pstart=start-2000; if (pstart<1) pstart=1;
    pend=start+2000;
  } else if (strand=="-") {
    pstart=end-2000; if (pstart<1) pstart=1;
    pend=end+2000;
  } else next;
  print chr, pstart-1, pend
}' "${GTF}" \
| sort -k1,1 -k2,2n \
| bedtools merge -i - \
> "${PROMOTER_BED}"

# -----------------------------
# Build merged gene-body BED
# -----------------------------
awk 'BEGIN{FS=OFS="\t"}
$3=="gene"{
  chr=$1; start=$4; end=$5;
  print chr, start-1, end
}' "${GTF}" \
| sort -k1,1 -k2,2n \
| bedtools merge -i - \
> "${GENEBODY_BED}"

# -----------------------------
# Classification function
# priority: promoter > intragenic > distal
# -----------------------------
classify_one () {
  local INBED="$1"
  local PREFIX="$2"

  local TMP_PROM="${OUTDIR}/${PREFIX}.promoter_overlap.tsv"
  local TMP_GENE="${OUTDIR}/${PREFIX}.genebody_overlap.tsv"
  local OUTTSV="${OUTDIR}/${PREFIX}.annot.tsv"

  bedtools intersect -a "${INBED}" -b "${PROMOTER_BED}" -u \
    | sort -k1,1 -k2,2n \
    > "${TMP_PROM}"

  bedtools intersect -a "${INBED}" -b "${GENEBODY_BED}" -u \
    | sort -k1,1 -k2,2n \
    > "${TMP_GENE}"

  python <<PY
import csv

inbed = "${INBED}"
prom = "${TMP_PROM}"
gene = "${TMP_GENE}"
outtsv = "${OUTTSV}"

def load_set(path):
    s = set()
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            key = (parts[0], parts[1], parts[2])
            s.add(key)
    return s

prom_set = load_set(prom)
gene_set = load_set(gene)

with open(inbed) as fin, open(outtsv, "w", newline="") as fout:
    writer = csv.writer(fout, delimiter="\t")
    writer.writerow(["chr","start","end","region_class"])
    for line in fin:
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        key = (parts[0], parts[1], parts[2])
        if key in prom_set:
            rc = "PROMOTER"
        elif key in gene_set:
            rc = "INTRAGENIC"
        else:
            rc = "DISTAL"
        writer.writerow([parts[0], parts[1], parts[2], rc])
PY
}

classify_one "${GAIN_BED}" "GAIN_signal_3class"
classify_one "${LOSS_BED}" "LOSS_signal_3class"

# -----------------------------
# Make summary table
# -----------------------------
python <<'PY'
import csv
from collections import Counter

files = {
    "GAIN": "08_peak_annotation_signal_3class/GAIN_signal_3class.annot.tsv",
    "LOSS": "08_peak_annotation_signal_3class/LOSS_signal_3class.annot.tsv",
}

out = "08_peak_annotation_signal_3class/summary/DU145_GAIN_LOSS_signal_3class_summary.tsv"

rows = []
for label, path in files.items():
    c = Counter()
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            c[row["region_class"]] += 1
    for cls in ["PROMOTER", "INTRAGENIC", "DISTAL"]:
        rows.append([label, cls, c.get(cls, 0)])

with open(out, "w", newline="") as fout:
    writer = csv.writer(fout, delimiter="\t")
    writer.writerow(["set", "region_class", "n"])
    writer.writerows(rows)
PY

echo "Done."
echo "Outputs:"
echo "  ${OUTDIR}/GAIN_signal_3class.annot.tsv"
echo "  ${OUTDIR}/LOSS_signal_3class.annot.tsv"
echo "  ${OUTDIR}/summary/DU145_GAIN_LOSS_signal_3class_summary.tsv"
