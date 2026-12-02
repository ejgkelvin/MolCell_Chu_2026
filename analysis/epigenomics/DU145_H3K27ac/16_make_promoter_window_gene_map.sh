#!/bin/bash
set -euo pipefail

cd /home/cc452/sicinskilab/cc452/DU145_H3K27ac

OUTDIR="10_gene_level_volcano"
mkdir -p "${OUTDIR}"

GTF="/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
TAB="09_scatter_inputs/chipSignals_DU145_H3K27ac_unionPeaks_500bp.tab"

WINDOW_BED="${OUTDIR}/DU145_H3K27ac_500bp_windows.bed"
PROMOTER_BED="${OUTDIR}/gencode_v32_gene_promoters_2kb.bed"
OVERLAP_TSV="${OUTDIR}/DU145_H3K27ac_500bp_windows_x_promoters.tsv"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

python <<'PY'
import csv

tab = "09_scatter_inputs/chipSignals_DU145_H3K27ac_unionPeaks_500bp.tab"
outbed = "10_gene_level_volcano/DU145_H3K27ac_500bp_windows.bed"

with open(tab) as f:
    header = f.readline().rstrip("\n").split()
    if header[0].startswith("#"):
        header[0] = header[0].lstrip("#").replace('"','').replace("'","")
    idx_chr, idx_start, idx_end = 0, 1, 2

    with open(outbed, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split()
            chrom = parts[idx_chr]
            start = parts[idx_start]
            end = parts[idx_end]
            window_id = f"{chrom}:{start}-{end}"
            w.writerow([chrom, start, end, window_id])
PY

python <<'PY'
import re
import csv

gtf = "/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
outbed = "10_gene_level_volcano/gencode_v32_gene_promoters_2kb.bed"

gene_id_re = re.compile(r'gene_id "([^"]+)"')
gene_name_re = re.compile(r'gene_name "([^"]+)"')

with open(gtf) as f, open(outbed, "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    for line in f:
        if not line or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        chrom, _, feature, start, end, _, strand, _, attrs = parts
        if feature != "gene":
            continue

        m_id = gene_id_re.search(attrs)
        m_name = gene_name_re.search(attrs)
        gene_id = m_id.group(1) if m_id else "NA"
        gene_name = m_name.group(1) if m_name else gene_id

        start = int(start)
        end = int(end)

        if strand == "+":
            pstart = max(1, start - 2000)
            pend = start + 2000
        elif strand == "-":
            pstart = max(1, end - 2000)
            pend = end + 2000
        else:
            continue

        # BED is 0-based, half-open
        w.writerow([chrom, pstart - 1, pend, gene_id, gene_name, strand])

PY

sort -k1,1 -k2,2n "${WINDOW_BED}" > "${WINDOW_BED}.sorted"
sort -k1,1 -k2,2n "${PROMOTER_BED}" > "${PROMOTER_BED}.sorted"

bedtools intersect \
  -a "${WINDOW_BED}.sorted" \
  -b "${PROMOTER_BED}.sorted" \
  -wa -wb \
  > "${OVERLAP_TSV}"

echo "Wrote:"
echo "  ${WINDOW_BED}.sorted"
echo "  ${PROMOTER_BED}.sorted"
echo "  ${OVERLAP_TSV}"
