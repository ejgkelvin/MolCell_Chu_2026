#!/bin/bash
#SBATCH -p short		# Partition to submit to
#SBATCH -t 0-12:00		# Time in minutes
#SBATCH -c 6                    # Number of cores requested
#SBATCH -N 1                    # Ensure that all cores are on one machine (span[hosts=1])
#SBATCH --mem=12G               # Memory total in GB (see also --mem-per-cpu)
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@hms.harvard.edu


# Load modules
module load gcc/6.2.0
module load python/2.7.12
module load macs2/2.1.1.20160309 

macs2 callpeak -t /n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/ToBeDoneBamCoverage/HCC1806_BRD4_Trametinib_JQ1_GSM2330577.fastq._aln.bam \
-c /n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/ToBeDoneBamCoverage/HCC1806_Input_GSM2330578.fastq._aln.bam \
-f BAM -g hs \
-n BRD4_HCC1806_Trametinib_JQ1_q0.05 -q 0.05 \
--outdir . 2> ~/sicinskilab/results/macs2-2.1.1.20160309/Chen/BRD4_HCC1806_Trametinib_JQ1_q0.05.log

