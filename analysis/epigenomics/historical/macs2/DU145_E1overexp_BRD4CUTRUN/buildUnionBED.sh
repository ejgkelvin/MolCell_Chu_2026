# If not loaded already:
# conda activate bedtools_env
# or: module load bedtools

# (Re)build the union of summits (if needed)
cat Ctr_1_q0.05_summits.bed \
    Ctr_2_q0.05_summits.bed \
    Ctr_3_q0.05_summits.bed \
    E1_1_q0.05_summits.bed \
    E1_2_q0.05_summits.bed \
    E1_3_q0.05_summits.bed \
  > all_summits.tmp.bed

sort -k1,1 -k2,2n all_summits.tmp.bed > all_summits.sorted.bed

bedtools merge -i all_summits.sorted.bed -d 250 > union_summits_250bp.bed

# ✅ Use bedtools slop with hg38.genome to clamp to chromosome boundaries
bedtools slop -i union_summits_250bp.bed -g hg38.genome -b 250 > union_summits_500bp.bed

# Quick sanity check
head union_summits_500bp.bed



