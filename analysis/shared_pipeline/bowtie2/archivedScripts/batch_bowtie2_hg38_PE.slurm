#!/bin/bash
#SBATCH -p short
#SBATCH -t 08:00:00
#SBATCH --job-name=bowtie2_batch
#SBATCH --cpus-per-task=15
#SBATCH --mem=48G
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@hms.harvard.edu

set -euo pipefail
IFS=$'\n\t'

# -------- Environment (conda-first) --------
if command -v conda >/dev/null 2>&1; then
  eval "$(conda shell.bash hook)"
  conda activate bowtie_env
else
  echo "ERROR: conda not found on PATH"; exit 1
fi

# Sanity: tools
command -v bowtie2 >/dev/null || { echo "ERROR: bowtie2 not found in bowtie_env"; exit 1; }
command -v samtools >/dev/null || { echo "ERROR: samtools not found in bowtie_env"; exit 1; }
SAMBAMBA_OK=true; command -v sambamba >/dev/null || { SAMBAMBA_OK=false; echo "NOTE: sambamba not found; will use samtools-only dedup path."; }

#############################
# Config — EDIT THESE
#############################
INDIR=~/sicinskilab/raw_data/ToBeDoneBowtie2
IDX=~/sicinskilab/reference_data/hg38        # bowtie2 index prefix (no extension)

OUTDIR=results/bowtie2
INTDIR=${OUTDIR}/intermediate_bams
LOGDIR=logs/bowtie2
THREADS="${SLURM_CPUS_PER_TASK:-15}"

B2_FLAGS="--local --very-sensitive-local"
MAPQ_MIN=30
KEEP_UNIQUE=true

mkdir -p "$OUTDIR" "$INTDIR" "$LOGDIR"

echo "[$(date)] Starting batch alignment"
echo "INDIR=$INDIR"
echo "IDX=$IDX"
echo "THREADS=$THREADS"
echo "SAMBAMBA_OK=$SAMBAMBA_OK"

shopt -s nullglob
# discover R1 files
r1_list=()
for pat in "$INDIR"/*_R1.fastq "$INDIR"/*_R1.fastq.gz "$INDIR"/*_R1.fq "$INDIR"/*_R1.fq.gz \
           "$INDIR"/*_1.fastq  "$INDIR"/*_1.fastq.gz  "$INDIR"/*_1.fq  "$INDIR"/*_1.fq.gz
do [[ -f "$pat" ]] && r1_list+=("$pat"); done
[[ ${#r1_list[@]} -gt 0 ]] || { echo "No R1 FASTQs found in $INDIR"; exit 1; }

sample_name_from_r1 () {
  local base name; base="$(basename "$1")"; name="$base"
  name="${name/_R1.fastq.gz/}"; name="${name/_R1.fq.gz/}"
  name="${name/_R1.fastq/}";    name="${name/_R1.fq/}"
  name="${name/_1.fastq.gz/}";  name="${name/_1.fq.gz/}"
  name="${name/_1.fastq/}";     name="${name/_1.fq/}"
  echo "$name"
}
r2_from_r1 () {
  local r2; r2="${1/_R1./_R2.}"; [[ "$r2" == "$1" ]] && r2="${1/_1./_2.}"; echo "$r2"
}

for R1 in "${r1_list[@]}"; do
  R2="$(r2_from_r1 "$R1")"
  if [[ ! -f "$R2" ]]; then
    echo "WARNING: missing pair for $R1 (expected $R2). Skipping."
    continue
  fi

  SAMPLE="$(sample_name_from_r1 "$R1")"
  echo "[$(date)] >>> SAMPLE=$SAMPLE"
  echo "R1=$R1"; echo "R2=$R2"

  B2_LOG="${LOGDIR}/${SAMPLE}.bowtie2.log"
  SORTED_BAM="${INTDIR}/${SAMPLE}.sorted.bam"

  # Align -> BAM -> sort
  bowtie2 -p "$THREADS" -q $B2_FLAGS -x "$IDX" -1 "$R1" -2 "$R2" \
    2> "$B2_LOG" \
  | samtools view -@ "$THREADS" -b - \
  | samtools sort -@ "$THREADS" -o "$SORTED_BAM" -

  if $SAMBAMBA_OK; then
    # Dedup with sambamba
    DEDUP_BAM="${OUTDIR}/${SAMPLE}.dedup.bam"
    sambamba markdup -t "$THREADS" --remove-duplicates "$SORTED_BAM" "$DEDUP_BAM"
    if [[ "$KEEP_UNIQUE" == true ]]; then
      FINAL_BAM="${OUTDIR}/${SAMPLE}.dedup.unique.bam"
      sambamba view -t "$THREADS" -f bam -F "not unmapped and not duplicate and mapping_quality >= ${MAPQ_MIN}" \
        "$DEDUP_BAM" > "$FINAL_BAM"
      samtools index -@ "$THREADS" "$FINAL_BAM"
    else
      samtools index -@ "$THREADS" "$DEDUP_BAM"
    fi
  else
    # Samtools-only dedup path (paired-end aware)
    NAME_SORT="${INTDIR}/${SAMPLE}.namesort.bam"
    samtools sort -@ "$THREADS" -n -o "$NAME_SORT" "$SORTED_BAM"
    FIXMATE="${INTDIR}/${SAMPLE}.fixmate.bam"
    samtools fixmate -@ "$THREADS" -m "$NAME_SORT" "$FIXMATE"
    COORD2="${INTDIR}/${SAMPLE}.coord2.bam"
    samtools sort -@ "$THREADS" -o "$COORD2" "$FIXMATE"
    DEDUP_BAM="${OUTDIR}/${SAMPLE}.dedup.bam"
    samtools markdup -@ "$THREADS" -r "$COORD2" "$DEDUP_BAM"
    if [[ "$KEEP_UNIQUE" == true ]]; then
      FINAL_BAM="${OUTDIR}/${SAMPLE}.dedup.unique.bam"
      samtools view -@ "$THREADS" -b -q "$MAPQ_MIN" "$DEDUP_BAM" -o "$FINAL_BAM"
      samtools index -@ "$THREADS" "$FINAL_BAM"
    else
      samtools index -@ "$THREADS" "$DEDUP_BAM"
    fi
  fi

  echo "[$(date)] Done SAMPLE=$SAMPLE"
done

echo "[$(date)] All samples processed."

done
