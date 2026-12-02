#!/bin/bash
#SBATCH --job-name=dt_WTvsAA_TSS
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=dt_WTvsAA_TSS.%j.out
#SBATCH --error=dt_WTvsAA_TSS.%j.err

set -euo pipefail

# -----------------------------
# USER INPUTS (EDIT)
# -----------------------------
# Your bigWigs
BWS=(
  WT1_aln.bam.bw
  WT2_aln.bam.bw
  WT3_aln.bam.bw
  AA1_aln.bam.bw
  AA2_aln.bam.bw
  AA3_aln.bam.bw
)
SAMPLE_LABELS=(WT1 WT2 WT3 AA1 AA2 AA3)

# GTF annotation (downloaded by the GTF SLURM job)
GTF="./annotation/gencode.v47.annotation.gtf"

# computeMatrix parameters
UP=2000
DOWN=2000
BINSIZE=25
SORT_SAMPLES=1   # deterministic ordering: sort by WT1 mean signal

# Output
OUTDIR="./deepTools_WTvsAA_TSS_refPoint_TSS"
PREFIX="WTvsAA_allGenes_TSS_${UP}bp_bin${BINSIZE}"
mkdir -p "${OUTDIR}"

TSS_BED="${OUTDIR}/${PREFIX}.TSS.bed"
MATRIX_GZ="${OUTDIR}/${PREFIX}.matrix.gz"
MATRIX_TAB="${OUTDIR}/${PREFIX}.matrix.tab"
REGIONS_SORTED="${OUTDIR}/${PREFIX}.regions.sorted.bed"

# -----------------------------
# Activate deepTools environment (batch-safe)
# - Recommended fix for: ADDR2LINE: unbound variable under "set -u"
# -----------------------------
if command -v conda >/dev/null 2>&1; then
  set +u
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate deeptools_env
  set -u
fi

# -----------------------------
# Sanity checks
# -----------------------------
[[ -s "${GTF}" ]] || { echo "ERROR: missing or empty GTF: ${GTF}" >&2; exit 1; }
for f in "${BWS[@]}"; do
  [[ -s "$f" ]] || { echo "ERROR: missing or empty bigWig: $f" >&2; exit 1; }
done

echo "computeMatrix: $(computeMatrix --version)"

# -----------------------------
# 0) Build gene-level TSS BED from GTF (one TSS per gene)
# -----------------------------
echo "[0/2] Build TSS BED from GTF ..."
python - "${GTF}" "${TSS_BED}" <<'PY'
import sys, re

gtf, out_bed = sys.argv[1], sys.argv[2]

def parse_attrs(attr):
    d = {}
    for m in re.finditer(r'(\S+)\s+"([^"]+)"', attr):
        d[m.group(1)] = m.group(2)
    return d

genes = {}
transcripts = {}

with open(gtf, "r") as f:
    for line in f:
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        chrom, source, feature, start, end, score, strand, frame, attr = parts
        start = int(start)
        end = int(end)
        a = parse_attrs(attr)

        gene_id = a.get("gene_id") or a.get("gene") or a.get("ID")
        gene_name = a.get("gene_name") or a.get("Name") or gene_id
        if gene_id is None:
            continue

        if feature == "gene":
            tss1 = start if strand == "+" else end
            tss0 = tss1 - 1
            genes[gene_id] = (chrom, tss0, tss1, gene_name, strand)

        # fallback if the GTF doesn't include gene features
        if feature in ("transcript", "mRNA") and gene_id not in transcripts:
            tss1 = start if strand == "+" else end
            tss0 = tss1 - 1
            transcripts[gene_id] = (chrom, tss0, tss1, gene_name, strand)

records = genes if len(genes) > 0 else transcripts

with open(out_bed, "w") as out:
    for gene_id, (chrom, tss0, tss1, gene_name, strand) in records.items():
        name = f"{gene_name}|{gene_id}"
        out.write(f"{chrom}\t{tss0}\t{tss1}\t{name}\t0\t{strand}\n")

print(f"Wrote {len(records)} TSS records to {out_bed}", file=sys.stderr)
PY

# sort + unique defensively (computeMatrix prefers sorted BED)
sort -k1,1 -k2,2n "${TSS_BED}" | awk 'BEGIN{OFS="\t"} !seen[$1,$2,$3,$4,$6]++' > "${TSS_BED}.tmp"
mv "${TSS_BED}.tmp" "${TSS_BED}"

echo "TSS BED: ${TSS_BED}"
echo "TSS count: $(wc -l < "${TSS_BED}")"

# -----------------------------
# 1) computeMatrix reference-point TSS
# -----------------------------
echo "[1/2] computeMatrix reference-point TSS ..."
computeMatrix reference-point \
  --referencePoint TSS \
  -b ${UP} -a ${DOWN} \
  -R "${TSS_BED}" \
  -S "${BWS[@]}" \
  --binSize ${BINSIZE} \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  --sortUsingSamples ${SORT_SAMPLES} \
  --outFileSortedRegions "${REGIONS_SORTED}" \
  --outFileNameMatrix "${MATRIX_TAB}" \
  --numberOfProcessors ${SLURM_CPUS_PER_TASK} \
  -o "${MATRIX_GZ}"

echo "DONE"
echo "  GTF:        ${GTF}"
echo "  TSS BED:    ${TSS_BED}"
echo "  Matrix gz:  ${MATRIX_GZ}"
echo "  Matrix tab: ${MATRIX_TAB}"
echo "  Regions:    ${REGIONS_SORTED}"


