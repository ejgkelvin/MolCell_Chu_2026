#!/bin/bash
set -euo pipefail

# or, if you use conda instead:
# source ~/.bashrc
# conda activate bedtools_env

# Path to genome file used earlier (2-column: chrom, size)
GENOME=hg38.genome     # or /full/path/to/hg38.genome

# 1) Concatenate all summits
cat AA1_q0.05_summits.bed \
    AA3_q0.05_summits.bed \
    WT2_q0.05_summits.bed  \
    WT3_q0.05_summits.bed  \
  > DU145AA_FlagCUTRUN_all_summits.tmp.bed

# 2) Sort
sort -k1,1 -k2,2n DU145AA_FlagCUTRUN_all_summits.tmp.bed \
  > DU145AA_FlagCUTRUN_all_summits.sorted.bed

# 3) Merge nearby summits into union sites (within 250 bp)
bedtools merge \
  -i DU145AA_FlagCUTRUN_all_summits.sorted.bed \
  -d 250 \
  > DU145AA_FlagCUTRUN_union_summits_250bp.bed

# 4) Expand ±250 bp around merged regions, clamped to chromosome bounds
bedtools slop \
  -i DU145AA_FlagCUTRUN_union_summits_250bp.bed \
  -g "$GENOME" \
  -b 250 \
  > DU145AA_FlagCUTRUN_union_summits_500bp.bed

# Quick sanity check
head DU145AA_FlagCUTRUN_union_summits_500bp.bed

