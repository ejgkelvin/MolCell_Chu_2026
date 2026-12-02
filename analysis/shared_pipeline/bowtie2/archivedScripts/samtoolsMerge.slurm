# this script can merge multiple bam files to 1 bam

#!/bin/bash
#SBATCH -p short                # partition name
#SBATCH -t 0-8:00               # hours:minutes runlimit after which job will be killed
#SBATCH -n 6            # number of cores requested -- this needs to be greater than or equal to the number of cores you plan to use to run your job
#SBATCH --job-name samtoolsSambamba                # Job name
#SBATCH -o %j.out                       # File to which standard out will be written
#SBATCH -e %j.err               # File to which standard error will be written
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@hms.harvard.edu


# set up the software environment
module load fastqc/0.11.3
module load gcc/6.2.0  
module load samtools/1.3.1


# merge
samtools merge -o APH_aln.bam APH-1_aln.bam APH-2_aln.bam






