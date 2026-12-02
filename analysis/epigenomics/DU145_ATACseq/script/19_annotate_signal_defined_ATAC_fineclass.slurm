#!/bin/bash
#SBATCH -J DU145_ATAC_fine
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=24G
#SBATCH -t 0-06:00
#SBATCH -o 09_logs/DU145_ATAC_fine.%j.out
#SBATCH -e 09_logs/DU145_ATAC_fine.%j.err

set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

cd "${SLURM_SUBMIT_DIR}"

OUTDIR=14_signal_defined_fine_annotation
rm -rf "${OUTDIR}"
mkdir -p "${OUTDIR}"

UPBED=11_signal_defined_from_mBW/DU145_ATAC_Tegto_signal_defined_UP.bed
DOWNBED=11_signal_defined_from_mBW/DU145_ATAC_Tegto_signal_defined_DOWN.bed
PROMOTER_BED=10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed
TSS_BED=10_anno/hg38.v32.TSS.transcripts.1bp.canon.bed
GTF=/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf

for f in "${UPBED}" "${DOWNBED}" "${PROMOTER_BED}" "${TSS_BED}" "${GTF}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: missing file ${f}" >&2
    exit 1
  fi
done

echo "Using bedtools:"
which bedtools
bedtools --version

sort -k1,1 -k2,2n "${PROMOTER_BED}" > "${OUTDIR}/promoter.sorted.bed"
sort -k1,1 -k2,2n "${TSS_BED}" > "${OUTDIR}/tss.sorted.bed"

# promoter-proximal shell: TSS +/-10 kb minus promoter
awk 'BEGIN{FS=OFS="\t"} {
  s=$2-10000; if (s<0) s=0;
  e=$3+10000;
  print $1, s, e
}' "${OUTDIR}/tss.sorted.bed" \
  | sort -k1,1 -k2,2n \
  | bedtools merge -i - \
  > "${OUTDIR}/tss_pm10kb_merged.bed"

bedtools subtract \
  -a "${OUTDIR}/tss_pm10kb_merged.bed" \
  -b "${OUTDIR}/promoter.sorted.bed" \
  > "${OUTDIR}/promoter_proximal_shell.bed"

# Build transcript-aware exon / intron / first intron using Python
python - <<'PY'
import re
from collections import defaultdict

gtf = "/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
outdir = "14_signal_defined_fine_annotation"

attr_re = re.compile(r'(\S+) "([^"]+)"')

transcripts = {}
exons_by_tx = defaultdict(list)

with open(gtf) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        chrom, source, feature, start, end, score, strand, frame, attrs = parts
        start = int(start) - 1
        end = int(end)
        if end <= start:
            continue
        ad = dict(attr_re.findall(attrs))
        tx = ad.get("transcript_id")
        if feature == "transcript" and tx:
            transcripts[tx] = (chrom, start, end, strand)
        elif feature == "exon" and tx:
            exons_by_tx[tx].append((chrom, start, end, strand))

first_introns = []
other_exons = []
deep_introns = []
all_gene_bodies = []

for tx, exons in exons_by_tx.items():
    if tx not in transcripts:
        continue
    chrom, tx_start, tx_end, strand = transcripts[tx]
    all_gene_bodies.append((chrom, tx_start, tx_end))

    exons = sorted(exons, key=lambda x: x[1])
    if strand == "-":
        exons_tx_order = list(reversed(exons))
    else:
        exons_tx_order = exons

    # first intron in transcript order
    if len(exons_tx_order) >= 2:
        e1 = exons_tx_order[0]
        e2 = exons_tx_order[1]
        intron_start = min(e1[2], e2[2])
        intron_end   = max(e1[1], e2[1])
        if intron_end > intron_start:
            first_introns.append((chrom, intron_start, intron_end))

    # all exons except first exon
    for ex in exons_tx_order[1:]:
        other_exons.append((ex[0], ex[1], ex[2]))

    # deeper introns = all introns except first intron
    introns = []
    exons_sorted = sorted(exons, key=lambda x: x[1])
    for i in range(len(exons_sorted)-1):
        s = exons_sorted[i][2]
        e = exons_sorted[i+1][1]
        if e > s:
            introns.append((chrom, s, e))
    if strand == "-":
        introns_tx_order = list(reversed(introns))
    else:
        introns_tx_order = introns
    for intr in introns_tx_order[1:]:
        deep_introns.append(intr)

def write_bed(records, path):
    with open(path, "w") as out:
        for chrom, start, end in records:
            if end > start:
                out.write(f"{chrom}\t{start}\t{end}\n")

write_bed(all_gene_bodies, f"{outdir}/transcript_gene_bodies.raw.bed")
write_bed(first_introns,  f"{outdir}/first_intron.raw.bed")
write_bed(other_exons,    f"{outdir}/other_exon.raw.bed")
write_bed(deep_introns,   f"{outdir}/deep_intron.raw.bed")
PY

for f in \
  transcript_gene_bodies.raw.bed \
  first_intron.raw.bed \
  other_exon.raw.bed \
  deep_intron.raw.bed
do
  sort -k1,1 -k2,2n "${OUTDIR}/${f}" | bedtools merge -i - > "${OUTDIR}/${f/.raw/}"
done

# remove promoter overlap from first intron / exons / deep intron
for cls in first_intron other_exon deep_intron; do
  bedtools subtract \
    -a "${OUTDIR}/${cls}.bed" \
    -b "${OUTDIR}/promoter.sorted.bed" \
    > "${OUTDIR}/${cls}.noprom.bed"
done

annotate_bed () {
  local INBED=$1
  local GROUP=$2
  local OUTTSV=$3

  sort -k1,1 -k2,2n "${INBED}" | uniq > "${OUTDIR}/${GROUP}.all.sorted.bed"

  bedtools intersect -u -a "${OUTDIR}/${GROUP}.all.sorted.bed" -b "${OUTDIR}/promoter.sorted.bed" \
    > "${OUTDIR}/${GROUP}.promoter_hits.bed"

  bedtools intersect -u -a "${OUTDIR}/${GROUP}.all.sorted.bed" -b "${OUTDIR}/promoter_proximal_shell.bed" \
    > "${OUTDIR}/${GROUP}.proximal_hits.bed"

  bedtools intersect -u -a "${OUTDIR}/${GROUP}.all.sorted.bed" -b "${OUTDIR}/first_intron.noprom.bed" \
    > "${OUTDIR}/${GROUP}.first_intron_hits.bed"

  bedtools intersect -u -a "${OUTDIR}/${GROUP}.all.sorted.bed" -b "${OUTDIR}/other_exon.noprom.bed" \
    > "${OUTDIR}/${GROUP}.other_exon_hits.bed"

  bedtools intersect -u -a "${OUTDIR}/${GROUP}.all.sorted.bed" -b "${OUTDIR}/deep_intron.noprom.bed" \
    > "${OUTDIR}/${GROUP}.deep_intron_hits.bed"

  {
    awk 'BEGIN{FS=OFS="\t"} {print $1,$2,$3,"Promoter"}' "${OUTDIR}/${GROUP}.promoter_hits.bed"
    awk 'BEGIN{FS=OFS="\t"} {print $1,$2,$3,"Promoter_proximal_intragenic"}' "${OUTDIR}/${GROUP}.proximal_hits.bed"
    awk 'BEGIN{FS=OFS="\t"} {print $1,$2,$3,"First_intron"}' "${OUTDIR}/${GROUP}.first_intron_hits.bed"
    awk 'BEGIN{FS=OFS="\t"} {print $1,$2,$3,"Other_exon"}' "${OUTDIR}/${GROUP}.other_exon_hits.bed"
    awk 'BEGIN{FS=OFS="\t"} {print $1,$2,$3,"Deep_intron"}' "${OUTDIR}/${GROUP}.deep_intron_hits.bed"
  } | awk 'BEGIN{FS=OFS="\t"}
      {
        key=$1 FS $2 FS $3
        cls=$4
        pri["Promoter"]=1
        pri["Promoter_proximal_intragenic"]=2
        pri["First_intron"]=3
        pri["Other_exon"]=4
        pri["Deep_intron"]=5
        if (!(key in best) || pri[cls] < pri[best[key]]) best[key]=cls
      }
      END{
        for (k in best) print k, best[k]
      }' \
    | sort -k1,1 -k2,2n \
    > "${OUTDIR}/${GROUP}.non_distal.best.tsv"

  awk 'BEGIN{FS=OFS="\t"}
       FNR==NR {cls[$1 FS $2 FS $3]=$4; next}
       {
         key=$1 FS $2 FS $3;
         if (key in cls) print $1,$2,$3,cls[key];
         else            print $1,$2,$3,"Distal";
       }' \
      "${OUTDIR}/${GROUP}.non_distal.best.tsv" \
      "${OUTDIR}/${GROUP}.all.sorted.bed" \
      > "${OUTTSV}"
}

annotate_bed "${UPBED}"   "UP"   "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_UP.fineclass.tsv"
annotate_bed "${DOWNBED}" "DOWN" "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_DOWN.fineclass.tsv"

{
  echo -e "Group\tClass\tCount"
  for grp in UP DOWN; do
    awk -v G="${grp}" 'BEGIN{FS=OFS="\t"} {n[$4]++} END{for(k in n) print G,k,n[k]}' \
      "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_${grp}.fineclass.tsv"
  done
} > "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_fineclass_summary.tsv"

echo
echo "Output files:"
ls -lh "${OUTDIR}"

echo
echo "Summary:"
cat "${OUTDIR}/DU145_ATAC_Tegto_signal_defined_fineclass_summary.tsv"
