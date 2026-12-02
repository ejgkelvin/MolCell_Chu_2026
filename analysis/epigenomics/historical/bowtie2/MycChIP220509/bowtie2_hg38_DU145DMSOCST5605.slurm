#!/bin/bash

#SBATCH -p short                # partition name
#SBATCH -t 0-10:00               # hours:minutes runlimit after which job will be killed
#SBATCH -n 12            # number of cores requested -- this needs to be greater than or equal to the number of cores you plan to use to run your job
#SBATCH --job-name batch_bowtie2                # Job name
#SBATCH -o %j.out                       # File to which standard out will be written
#SBATCH -e %j.err               # File to which standard error will be written
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@hms.harvard.edu


# set up the software environment
module load fastqc/0.11.3
module load gcc/6.2.0  
module load bowtie2/2.2.9


# Run bowtie2
bowtie2 -p 12 -q --local -x ~/sicinskilab/reference_data/hg38 -1 ~/sicinskilab/raw_data/ToBeDoneBowtie2/20220506_DU145DMSOCST5605_CC10019_S118_R1_001.fastq.gz -2 ~/sicinskilab/raw_data/ToBeDoneBowtie2/20220506_DU145DMSOCST5605_CC10019_S118_R2_001.fastq.gz -S DU145DMSOCST5605.notSorted.sam 2> DU145DMSOCST5605.log






