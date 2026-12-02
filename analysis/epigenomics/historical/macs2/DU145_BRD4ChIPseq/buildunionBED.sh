#!/bin/bash
set -euo pipefail

# or, if you use conda instead:
# source ~/.bashrc
# conda activate bedtools_env

# Path to genome file used earlier (2-column: chrom, size)
GENOME=hg38.genome     # or /full/path/to/hg38.genome

# 1) Concatenate all summits
cat DMSO1_q0.05_summits.bed \
    DMSO2_q0.05_summits.bed \
    DMSO3_q0.05_summits.bed \
    PF1_q0.05_summits.bed  \
    PF2_q0.05_summits.bed  \
    PF3_q0.05_summits.bed  \
  > DU145_BRD4ChIPseq_all_summits.tmp.bed

# 2) Sort
sort -k1,1 -k2,2n DU145_BRD4ChIPseq_all_summits.tmp.bed \
  > DU145_BRD4ChIPseq_all_summits.sorted.bed

# 3) Merge nearby summits into union sites (within 250 bp)
bedtools merge \
  -i DU145_BRD4ChIPseq_all_summits.sorted.bed \
  -d 250 \
  > DU145_BRD4ChIPseq_union_summits_250bp.bed

# 4) Expand ±250 bp around merged regions, clamped to chromosome bounds
bedtools slop \
  -i DU145_BRD4ChIPseq_union_summits_250bp.bed \
  -g "$GENOME" \
  -b 250 \
  > DU145_BRD4ChIPseq_union_summits_500bp.bed

# Quick sanity check
head DU145_BRD4ChIPseq_union_summits_500bp.bed

