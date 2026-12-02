#!/bin/bash
#SBATCH -J H3K27ac_annotBT
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -o slurm_annotBT_%j.out
#SBATCH -e slurm_annotBT_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

GTF="/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
[[ -s "${GTF}" ]] || { echo "[ERROR] GTF not found: ${GTF}"; exit 1; }

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env
set -u

OUT="downstream/annotation_bedtools"
mkdir -p "${OUT}"

GAIN="downstream/H3K27ac_GAIN_in_Tegto_padj0.05_lfc1.bed"
LOSS="downstream/H3K27ac_LOSS_in_Tegto_padj0.05_lfc1.bed"
[[ -s "${GAIN}" ]] || { echo "[ERROR] Missing: ${GAIN}"; exit 1; }
[[ -s "${LOSS}" ]] || { echo "[ERROR] Missing: ${LOSS}"; exit 1; }

TSSBED_ALL="${OUT}/hg38_TSS_gencodev32.ALL.bed"
TSSBED="${OUT}/hg38_TSS_gencodev32.filteredToPeaks.bed"
CHRLIST="${OUT}/chroms_in_peaks.txt"

# 1) Build TSS BED from transcript features (includes alt contigs)
awk -v OFS="\t" '
$0 ~ /^#/ {next}
$3=="transcript" {
  chr=$1; start=$4; end=$5; strand=$7;

  gene_id="NA"; gene_name="NA";
  if (match($0, /gene_id "([^"]+)"/, a)) gene_id=a[1];
  if (match($0, /gene_name "([^"]+)"/, b)) gene_name=b[1];

  if (strand=="+") tss=start-1;
  else if (strand=="-") tss=end-1;
  else next;

  if (tss<0) tss=0;
  name=gene_name; if (name=="NA" || name=="") name=gene_id;

  print chr, tss, tss+1, name, 0, strand
}' "${GTF}" \
| sort -k1,1 -k2,2n \
| awk '!seen[$1 FS $2 FS $4]++' \
> "${TSSBED_ALL}"

echo "[INFO] TSS BED (ALL contigs) lines:"
wc -l "${TSSBED_ALL}"

# 2) Chromosome list from peak BEDs (union)
cat "${GAIN}" "${LOSS}" | cut -f1 | sort -u > "${CHRLIST}"
echo "[INFO] Chromosomes in peaks:"
wc -l "${CHRLIST}"
head -n 50 "${CHRLIST}"

# 3) Filter TSS BED to only chroms in peaks
awk 'NR==FNR{ok[$1]=1; next} ok[$1]' "${CHRLIST}" "${TSSBED_ALL}" > "${TSSBED}"
echo "[INFO] TSS BED (filtered to peaks) lines:"
wc -l "${TSSBED}"

# 4) Closest TSS + signed distance
bedtools closest -a "${GAIN}" -b "${TSSBED}" -D a > "${OUT}/GAIN_in_Tegto.closestTSS.tsv"
bedtools closest -a "${LOSS}" -b "${TSSBED}" -D a > "${OUT}/LOSS_in_Tegto.closestTSS.tsv"

# 5) Add header + promoter flag (±2kb)
for f in "${OUT}/GAIN_in_Tegto.closestTSS.tsv" "${OUT}/LOSS_in_Tegto.closestTSS.tsv"; do
  out="${f%.tsv}.annot.tsv"
  {
    echo -e "peak_chr\tpeak_start\tpeak_end\tpeak_id\tpeak_score\tpeak_strand\ttss_chr\ttss_start\ttss_end\tgene\tgene_score\tgene_strand\tdist_to_tss\tis_promoter_2kb"
    awk -v OFS="\t" '{
      dist=$NF;
      prom=(dist>=-2000 && dist<=2000) ? "TRUE" : "FALSE";
      print $0, prom
    }' "$f"
  } > "$out"
  echo "[INFO] Wrote: $out"
done

echo "[INFO] Done. Outputs:"
ls -lh "${OUT}" | sed -n '1,200p'
