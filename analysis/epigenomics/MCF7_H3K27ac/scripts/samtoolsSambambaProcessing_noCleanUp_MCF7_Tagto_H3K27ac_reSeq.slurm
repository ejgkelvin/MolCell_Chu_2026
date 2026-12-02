#!/bin/bash
#SBATCH -p short                # partition name
#SBATCH -t 0-8:00               # hours:minutes runlimit after which job will be killed
#SBATCH -n 6            # number of cores requested -- this needs to be greater than or equal to the number of cores you plan to use to run your job
#SBATCH --job-name samtoolsSambamba                # Job name
#SBATCH -o %j.out                       # File to which standard out will be written
#SBATCH -e %j.err               # File to which standard error will be written
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu


# set up the software environment
module load fastqc/0.11.3
module load gcc/6.2.0  
module load samtools/1.3.1
export PATH=/n/app/bcbio/tools/bin:$PATH 	# for using 'sambamba'


# Create BAM from SAM
samtools view -h -S -b -@ 6 -o MCF7_Tagto_H3K27ac_reSeq.notSorted.bam MCF7_Tagto_H3K27ac_reSeq.notSorted.sam

# Sort BAM file by genomic coordinates
sambamba sort -t 6 -o MCF7_Tagto_H3K27ac_reSeq.sorted.bam MCF7_Tagto_H3K27ac_reSeq.notSorted.bam

# Filter out duplicates
sambamba view -h -t 6 -f bam -F "[XS] == null and not unmapped " MCF7_Tagto_H3K27ac_reSeq.sorted.bam > MCF7_Tagto_H3K27ac_reSeq_aln.bam

#Index the final aln_bam file
samtools index MCF7_Tagto_H3K27ac_reSeq_aln.bam MCF7_Tagto_H3K27ac_reSeq_aln.bam.bai





