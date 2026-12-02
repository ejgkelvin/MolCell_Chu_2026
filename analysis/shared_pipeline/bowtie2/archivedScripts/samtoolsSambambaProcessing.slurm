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
export PATH=/n/app/bcbio/tools/bin:$PATH 	# for using 'sambamba'


# Create BAM from SAM
samtools view -h -S -b -@ 6 -o H1650-EV-2.notSorted.bam H1650-EV-2.notSorted.sam

# Sort BAM file by genomic coordinates
sambamba sort -t 6 -o H1650-EV-2.sorted.bam H1650-EV-2.notSorted.bam

# Filter out duplicates
sambamba view -h -t 6 -f bam -F "[XS] == null and not unmapped " H1650-EV-2.sorted.bam > H1650-EV-2_aln.bam

#Index the final aln_bam file
samtools index H1650-EV-2_aln.bam H1650-EV-2_aln.bam.bai

# Move intermediate files out of the bowtie2 directory
mv *H1650-EV-2.sorted* intermediate_bams/
mv *H1650-EV-2.notSorted* intermediate_bams/




