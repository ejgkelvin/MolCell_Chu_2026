#!/bin/bash

#SBATCH -p short                # partition name
#SBATCH -t 0-12:00               # hours:minutes runlimit after which job will be killed
#SBATCH -n 15            # number of cores requested -- this needs to be greater than or equal to the number of cores you plan to use to run your job
#SBATCH --mem 20G
#SBATCH --job-name batch_bowtie2                # Job name
#SBATCH -o %j.out                       # File to which standard out will be written
#SBATCH -e %j.err               # File to which standard error will be written
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu


# set up the software environment
module load fastqc/0.11.3
module load gcc/6.2.0  
module load bowtie2/2.2.9


echo "Processing file $fq"

# Run bowtie2
bowtie2 -p 15 -q --local -x ~/sicinskilab/reference_data/hg38 -1 ~/sicinskilab/raw_data/ToBeDoneBowtie2/20250507_DU145_PFJQ1_BRD4_3_CC13135_S84_L004_R1_001.fastq.gz -2 ~/sicinskilab/raw_data/ToBeDoneBowtie2/20250507_DU145_PFJQ1_BRD4_3_CC13135_S84_L004_R1_001.fastq.gz -S DU145_PFJQ1_BRD4_3.notSorted.sam





