#!/bin/bash
#SBATCH -J H3K9me3_AnnotTSS
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=12G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

# >>> SET THIS to the SAME gencode.v32 GTF you used for H3K27me3 <<<
GTF="/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env

mkdir -p downstream/annotation_bedtools

# Sanity checks
test -s "$GTF"
test -s peaks/union/union_peaks.bed
test -s deseq2/H3K9me3_GAIN_in_Tegto_padj0.05_lfc1.bed
test -s deseq2/H3K9me3_LOSS_in_Tegto_padj0.05_lfc1.bed
test -s 07_make_tss_from_gtf.sh
test -s 07_annotate_peaks_to_tss.sh

bash 07_make_tss_from_gtf.sh "$GTF" peaks/union/union_peaks.bed downstream/annotation_bedtools

bash 07_annotate_peaks_to_tss.sh deseq2/H3K9me3_GAIN_in_Tegto_padj0.05_lfc1.bed H3K9me3 2000
bash 07_annotate_peaks_to_tss.sh deseq2/H3K9me3_LOSS_in_Tegto_padj0.05_lfc1.bed H3K9me3 2000
bash 07_annotate_peaks_to_tss.sh peaks/union/union_peaks.bed H3K9me3 2000

echo "[OK] Annotation done. See downstream/annotation_bedtools/"
