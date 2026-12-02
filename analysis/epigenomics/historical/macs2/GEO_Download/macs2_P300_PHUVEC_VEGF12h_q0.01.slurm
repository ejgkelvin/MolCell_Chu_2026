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

macs2 callpeak -t /n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/ToBeDoneBamCoverage/P300_PHUVEC_VEGF_12h_GSM1009630.fastq._aln.bam \
-c /n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/ToBeDoneBamCoverage/P300_PHUVEC_Input.fastq._aln.bam \
-f BAM -g hs \
-n P300_PHUVEC_VEGF_12h_q0.01 -q 0.01 \
--outdir . 2> ~/sicinskilab/results/macs2-2.1.1.20160309/Chen/P300_PHUVEC_VEGF_12h_q0.01.log

