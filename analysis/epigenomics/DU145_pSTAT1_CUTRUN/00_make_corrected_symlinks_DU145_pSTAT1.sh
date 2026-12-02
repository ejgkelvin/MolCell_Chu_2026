#!/bin/bash
set -euo pipefail

mkdir -p corrected_names/fastq corrected_names/bam

# -------------------------
# FASTQ symlinks
# -------------------------
ln -sfn "$(pwd)/20260409_DU145_Veh_1_CC14031_S189_L008_R1_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Tegto_1_CC14031_S189_L008_R1_001.fastq.gz"
ln -sfn "$(pwd)/20260409_DU145_Veh_1_CC14031_S189_L008_R2_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Tegto_1_CC14031_S189_L008_R2_001.fastq.gz"

ln -sfn "$(pwd)/20260409_DU145_Tegto_1_CC14031_S192_L008_R1_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Veh_1_CC14031_S192_L008_R1_001.fastq.gz"
ln -sfn "$(pwd)/20260409_DU145_Tegto_1_CC14031_S192_L008_R2_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Veh_1_CC14031_S192_L008_R2_001.fastq.gz"

ln -sfn "$(pwd)/20260409_DU145_Veh_2_CC14031_S190_L008_R1_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Veh_2_CC14031_S190_L008_R1_001.fastq.gz"
ln -sfn "$(pwd)/20260409_DU145_Veh_2_CC14031_S190_L008_R2_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Veh_2_CC14031_S190_L008_R2_001.fastq.gz"

ln -sfn "$(pwd)/20260409_DU145_Veh_3_CC14031_S191_L008_R1_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Veh_3_CC14031_S191_L008_R1_001.fastq.gz"
ln -sfn "$(pwd)/20260409_DU145_Veh_3_CC14031_S191_L008_R2_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Veh_3_CC14031_S191_L008_R2_001.fastq.gz"

ln -sfn "$(pwd)/20260409_DU145_Tegto_2_CC14031_S193_L008_R1_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Tegto_2_CC14031_S193_L008_R1_001.fastq.gz"
ln -sfn "$(pwd)/20260409_DU145_Tegto_2_CC14031_S193_L008_R2_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Tegto_2_CC14031_S193_L008_R2_001.fastq.gz"

ln -sfn "$(pwd)/20260409_DU145_Tegto_3_CC14031_S194_L008_R1_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Tegto_3_CC14031_S194_L008_R1_001.fastq.gz"
ln -sfn "$(pwd)/20260409_DU145_Tegto_3_CC14031_S194_L008_R2_001.fastq.gz" \
         "corrected_names/fastq/20260409_DU145_Tegto_3_CC14031_S194_L008_R2_001.fastq.gz"

# -------------------------
# BAM symlinks
# -------------------------
ln -sfn "$(pwd)/bam/DU145_Veh_1.sorted.bam"      "corrected_names/bam/DU145_Tegto_1.sorted.bam"
ln -sfn "$(pwd)/bam/DU145_Veh_1.sorted.bam.bai"  "corrected_names/bam/DU145_Tegto_1.sorted.bam.bai"
ln -sfn "$(pwd)/bam/DU145_Veh_1.flagstat.txt"    "corrected_names/bam/DU145_Tegto_1.flagstat.txt"

ln -sfn "$(pwd)/bam/DU145_Tegto_1.sorted.bam"     "corrected_names/bam/DU145_Veh_1.sorted.bam"
ln -sfn "$(pwd)/bam/DU145_Tegto_1.sorted.bam.bai" "corrected_names/bam/DU145_Veh_1.sorted.bam.bai"
ln -sfn "$(pwd)/bam/DU145_Tegto_1.flagstat.txt"   "corrected_names/bam/DU145_Veh_1.flagstat.txt"

ln -sfn "$(pwd)/bam/DU145_Veh_2.sorted.bam"      "corrected_names/bam/DU145_Veh_2.sorted.bam"
ln -sfn "$(pwd)/bam/DU145_Veh_2.sorted.bam.bai"  "corrected_names/bam/DU145_Veh_2.sorted.bam.bai"
ln -sfn "$(pwd)/bam/DU145_Veh_2.flagstat.txt"    "corrected_names/bam/DU145_Veh_2.flagstat.txt"

ln -sfn "$(pwd)/bam/DU145_Veh_3.sorted.bam"      "corrected_names/bam/DU145_Veh_3.sorted.bam"
ln -sfn "$(pwd)/bam/DU145_Veh_3.sorted.bam.bai"  "corrected_names/bam/DU145_Veh_3.sorted.bam.bai"
ln -sfn "$(pwd)/bam/DU145_Veh_3.flagstat.txt"    "corrected_names/bam/DU145_Veh_3.flagstat.txt"

ln -sfn "$(pwd)/bam/DU145_Tegto_2.sorted.bam"      "corrected_names/bam/DU145_Tegto_2.sorted.bam"
ln -sfn "$(pwd)/bam/DU145_Tegto_2.sorted.bam.bai"  "corrected_names/bam/DU145_Tegto_2.sorted.bam.bai"
ln -sfn "$(pwd)/bam/DU145_Tegto_2.flagstat.txt"    "corrected_names/bam/DU145_Tegto_2.flagstat.txt"

ln -sfn "$(pwd)/bam/DU145_Tegto_3.sorted.bam"      "corrected_names/bam/DU145_Tegto_3.sorted.bam"
ln -sfn "$(pwd)/bam/DU145_Tegto_3.sorted.bam.bai"  "corrected_names/bam/DU145_Tegto_3.sorted.bam.bai"
ln -sfn "$(pwd)/bam/DU145_Tegto_3.flagstat.txt"    "corrected_names/bam/DU145_Tegto_3.flagstat.txt"

ln -sfn "$(pwd)/bam/DMSOInput_aln.bam"      "corrected_names/bam/DMSOInput_aln.bam"
ln -sfn "$(pwd)/bam/DMSOInput_aln.bam.bai"  "corrected_names/bam/DMSOInput_aln.bam.bai"
ln -sfn "$(pwd)/bam/PFInput_aln.bam"        "corrected_names/bam/PFInput_aln.bam"
ln -sfn "$(pwd)/bam/PFInput_aln.bam.bai"    "corrected_names/bam/PFInput_aln.bam.bai"

echo "Corrected symlinks created."
