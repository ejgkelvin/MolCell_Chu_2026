#!/bin/bash

#SBATCH -p short                # partition name
#SBATCH -t 0-8:00               # hours:minutes runlimit after which job will be killed
#SBATCH -n 15            # number of cores requested -- this needs to be greater than or equal to the number of cores you plan to use to run your job
#SBATCH --mem 20G
#SBATCH --job-name batch_bowtie2                # Job name
#SBATCH -o %j.out                       # File to which standard out will be written
#SBATCH -e %j.err               # File to which standard error will be written
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

fq=$1

#grab base of file name for naming outputs
base=`basename $fq. -R1_001_fastq.gz`


#directory with bowtie genome index
genome=/n/data2/dfci/cancerbio/sicinski/reference_data/hg38

#set up output filenames and locations
align_out=/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/${base}_unsorted.sam
align_bam=/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/${base}_unsorted.bam
align_sorted=/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/${base}_sorted.bam
align_filtered=/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/${base}_aln.bam

#set up more variables for 2 additional directories to help clean up the results folder
bowtie_results=/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9
intermediate_bams=/n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/intermediate_bams

# set up the software environment
module load fastqc/0.11.3
module load gcc/6.2.0
module load bowtie2/2.2.9
module load samtools/1.3.1
export PATH=/n/app/bcbio/tools/bin:$PATH        # for using 'sambamba'


# Loop over all R1 files
for READ1 in ~/sicinskilab/raw_data/ToBeDoneBowtie2/*_R1_001.fastq.gz

echo "Processing file $READ1"

do
    # Derive READ2 name by replacing R1 with R2
    READ2=${READ1/_R1_/_R2_}


# Run bowtie2
bowtie2 -p $THREADS -q --local -x $genome -1 $READ1 -2 $READ2 -S $align_out


# Create BAM from SAM
samtools view -h -S -b -@ 6 -o $align_bam $align_out

# Sort BAM file by genomic coordinates
sambamba sort -t 6 -o $align_sorted $align_bam

# Filter out duplicates
sambamba view -h -t 6 -f bam -F "[XS] == null and not unmapped " $align_sorted > $align_filtered

#Index the final aln_bam file
samtools index $align_filtered $align_filtered.bai

# Move intermediate files out of the bowtie2 directory
mv $bowtie_results/${base}*sorted* $intermediate_bams





