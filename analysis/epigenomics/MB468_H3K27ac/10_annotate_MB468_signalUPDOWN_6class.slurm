#!/bin/bash
#SBATCH -J MB468_6class
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=16000
#SBATCH -t 04:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

CONDA_BASE="/n/app/conda/miniforge3/24.11.3-0"
BEDTOOLS_ENV="/home/cc452/.conda/envs/bedtools_env"

WORKDIR="/home/cc452/sicinskilab/cc452/MB468_H3K27ac"
cd "${WORKDIR}"

mkdir -p logs 10_annotation_6class tmp_6class

source "${CONDA_BASE}/etc/profile.d/conda.sh"
set +u
conda activate "${BEDTOOLS_ENV}"
set -u

GTF="/home/cc452/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"

UPBED="08_signal_defined_regions/MB468_H3K27ac_signalUP_rawP0.05_500bp.bed"
DOWNBED="08_signal_defined_regions/MB468_H3K27ac_signalDOWN_rawP0.05_500bp.bed"

OUTDIR="10_annotation_6class"
TMPDIR="tmp_6class"

PROM_BED="${OUTDIR}/gencode_v32_promoter_TSS2kb_merged.bed"
GENE_BED="${OUTDIR}/gencode_v32_gene_merged.bed"
EXON_BED="${OUTDIR}/gencode_v32_exon_merged.bed"
INTRON_BED="${OUTDIR}/gencode_v32_intron_merged.bed"
FIRSTINTRON_BED="${OUTDIR}/gencode_v32_first_intron_merged.bed"
PPROX_BED="${OUTDIR}/gencode_v32_promoter_proximal_intragenic_merged.bed"
OTHEREXON_BED="${OUTDIR}/gencode_v32_other_exon_nonpromoter_merged.bed"
DEEPINTRON_BED="${OUTDIR}/gencode_v32_deep_intron_merged.bed"

for f in "${GTF}" "${UPBED}" "${DOWNBED}"; do
  [[ -s "${f}" ]] || { echo "[ERROR] Missing file: ${f}" >&2; exit 1; }
done

# ---------------------------
# Build promoter BED
# ---------------------------
awk 'BEGIN{FS=OFS="\t"}
$0 !~ /^#/ && $3=="gene" {
  chr=$1; start=$4-1; end=$5; strand=$7;
  if(start<0) start=0;
  tss=(strand=="+") ? start : end-1;
  s=tss-2000; e=tss+2000;
  if(s<0) s=0;
  print chr,s,e
}' "${GTF}" \
| awk '$1 ~ /^chr/' \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - > "${PROM_BED}"

# ---------------------------
# Build merged gene and exon BEDs
# ---------------------------
awk 'BEGIN{FS=OFS="\t"}
$0 !~ /^#/ && $3=="gene" {
  chr=$1; start=$4-1; end=$5;
  if(start<0) start=0;
  print chr,start,end
}' "${GTF}" \
| awk '$1 ~ /^chr/' \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - > "${GENE_BED}"

awk 'BEGIN{FS=OFS="\t"}
$0 !~ /^#/ && $3=="exon" {
  chr=$1; start=$4-1; end=$5;
  if(start<0) start=0;
  print chr,start,end
}' "${GTF}" \
| awk '$1 ~ /^chr/' \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - > "${EXON_BED}"

# ---------------------------
# Build transcript-wise introns and first introns
# ---------------------------
awk 'BEGIN{FS=OFS="\t"}
$0 !~ /^#/ && $3=="exon" {
  chr=$1; s=$4-1; e=$5; strand=$7;
  tid=""; gid="";
  n=split($9,a,";");
  for(i=1;i<=n;i++){
    gsub(/^[ \t]+|[ \t]+$/,"",a[i]);
    if(a[i] ~ /^transcript_id /){
      tid=a[i]; sub(/^transcript_id "/,"",tid); sub(/"$/,"",tid)
    }
    if(a[i] ~ /^gene_id /){
      gid=a[i]; sub(/^gene_id "/,"",gid); sub(/"$/,"",gid)
    }
  }
  if(chr ~ /^chr/ && tid!=""){
    print chr,s,e,strand,tid,gid
  }
}' "${GTF}" \
| LC_ALL=C sort -k5,5 -k2,2n > "${TMPDIR}/all_exons_by_tx.tsv"

python - <<'PY'
import csv
from collections import defaultdict

inp = "tmp_6class/all_exons_by_tx.tsv"
out_introns = "tmp_6class/all_introns.bed"
out_first = "tmp_6class/first_introns.bed"

tx = defaultdict(list)
with open(inp) as f:
    r = csv.reader(f, delimiter="\t")
    for row in r:
        chrom, s, e, strand, tid, gid = row
        tx[(tid, chrom, strand)].append((int(s), int(e)))

with open(out_introns, "w") as fo_all, open(out_first, "w") as fo_first:
    for (tid, chrom, strand), exons in tx.items():
        exons = sorted(exons, key=lambda x: x[0])
        introns = []
        for i in range(len(exons)-1):
            s = exons[i][1]
            e = exons[i+1][0]
            if e > s:
                introns.append((s,e))
        if not introns:
            continue
        for s,e in introns:
            fo_all.write(f"{chrom}\t{s}\t{e}\n")
        first = introns[0] if strand == "+" else introns[-1]
        fo_first.write(f"{chrom}\t{first[0]}\t{first[1]}\n")
PY

LC_ALL=C sort -k1,1 -k2,2n "${TMPDIR}/all_introns.bed" | bedtools merge -i - > "${INTRON_BED}"
LC_ALL=C sort -k1,1 -k2,2n "${TMPDIR}/first_introns.bed" | bedtools merge -i - > "${FIRSTINTRON_BED}"

# ---------------------------
# Other exon = exon minus promoter
# ---------------------------
bedtools subtract -a "${EXON_BED}" -b "${PROM_BED}" > "${OTHEREXON_BED}"

# ---------------------------
# Promoter-proximal intragenic
# gene body within +/-2 kb outside promoter, excluding promoter itself
# ---------------------------
bedtools slop -i "${PROM_BED}" -g <(awk 'BEGIN{FS=OFS="\t"} {print $1,$3}' "${GENE_BED}") -b 2000 \
| bedtools intersect -u -a - -b "${GENE_BED}" \
| bedtools subtract -a - -b "${PROM_BED}" \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - > "${PPROX_BED}"

# ---------------------------
# Deep intron = intron minus promoter-proximal minus promoter minus first intron
# ---------------------------
bedtools subtract -a "${INTRON_BED}" -b "${PROM_BED}" \
| bedtools subtract -a - -b "${PPROX_BED}" \
| bedtools subtract -a - -b "${FIRSTINTRON_BED}" \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - > "${DEEPINTRON_BED}"

annotate_one () {
  local INBED="$1"
  local PREFIX="$2"

  local PROM="${OUTDIR}/${PREFIX}.Promoter.bed"
  local PPROX="${OUTDIR}/${PREFIX}.Promoter_proximal_intragenic.bed"
  local FINTR="${OUTDIR}/${PREFIX}.First_intron.bed"
  local DINTR="${OUTDIR}/${PREFIX}.Deep_intron.bed"
  local OEXON="${OUTDIR}/${PREFIX}.Other_exon.bed"
  local DIST="${OUTDIR}/${PREFIX}.Distal.bed"

  local ANN="${OUTDIR}/${PREFIX}.annotated.tsv"
  local SUM="${OUTDIR}/${PREFIX}.summary.tsv"

  bedtools intersect -u -a "${INBED}" -b "${PROM_BED}" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${PROM}"

  bedtools intersect -u -a "${INBED}" -b "${PPROX_BED}" \
    | bedtools intersect -v -a - -b "${PROM}" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${PPROX}"

  bedtools intersect -u -a "${INBED}" -b "${FIRSTINTRON_BED}" \
    | bedtools intersect -v -a - -b "${PROM}" \
    | bedtools intersect -v -a - -b "${PPROX}" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${FINTR}"

  bedtools intersect -u -a "${INBED}" -b "${DEEPINTRON_BED}" \
    | bedtools intersect -v -a - -b "${PROM}" \
    | bedtools intersect -v -a - -b "${PPROX}" \
    | bedtools intersect -v -a - -b "${FINTR}" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${DINTR}"

  bedtools intersect -u -a "${INBED}" -b "${OTHEREXON_BED}" \
    | bedtools intersect -v -a - -b "${PROM}" \
    | bedtools intersect -v -a - -b "${PPROX}" \
    | bedtools intersect -v -a - -b "${FINTR}" \
    | bedtools intersect -v -a - -b "${DINTR}" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${OEXON}"

  cat "${PROM}" "${PPROX}" "${FINTR}" "${DINTR}" "${OEXON}" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${TMPDIR}/${PREFIX}.non_distal.bed"

  bedtools intersect -v -a "${INBED}" -b "${TMPDIR}/${PREFIX}.non_distal.bed" \
    | LC_ALL=C sort -k1,1 -k2,2n > "${DIST}"

  {
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,"Promoter"}' "${PROM}"
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,"Promoter_proximal_intragenic"}' "${PPROX}"
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,"First_intron"}' "${FINTR}"
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,"Deep_intron"}' "${DINTR}"
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,"Other_exon"}' "${OEXON}"
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,"Distal"}' "${DIST}"
  } | LC_ALL=C sort -k1,1 -k2,2n > "${ANN}"

  awk 'BEGIN{FS=OFS="\t"}
    {count[$7]++}
    END{
      order[1]="Distal";
      order[2]="First_intron";
      order[3]="Deep_intron";
      order[4]="Other_exon";
      order[5]="Promoter_proximal_intragenic";
      order[6]="Promoter";
      print "Class","Count","Percent";
      total=0;
      for(i=1;i<=6;i++) total += count[order[i]];
      for(i=1;i<=6;i++){
        c = count[order[i]] + 0;
        p = (total>0 ? 100*c/total : 0);
        printf "%s\t%d\t%.1f\n", order[i], c, p;
      }
    }' "${ANN}" > "${SUM}"
}

annotate_one "${UPBED}"   "MB468_signalUP_rawP0.05_500bp_6class"
annotate_one "${DOWNBED}" "MB468_signalDOWN_rawP0.05_500bp_6class"

echo "[OK] Wrote 6-class annotation outputs in ${OUTDIR}"
