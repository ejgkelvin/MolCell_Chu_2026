#!/bin/bash

# Load required modules
module load fastqc/0.11.3
module load gcc/6.2.0  
module load samtools/1.3.1
export PATH=/n/app/bcbio/tools/bin:$PATH  # for using 'sambamba'


#give a intuitive name to $1
Protein=$1


# Extract base name (without extension)

base=`basename $Protein .notSorted.sam`
echo "Sample name is $base"









    # Step 1: Convert SAM to BAM
    samtools view -h -S -b -@ 6 -o $base.notSorted.bam $Protein

    # Step 2: Sort BAM file
    sambamba sort -t 6 -o $base.sorted.bam $base.notSorted.bam

    # Step 3: Filter out duplicates and unmapped reads
    sambamba view -h -t 6 -f bam -F "[XS] == null and not unmapped " $base.sorted.bam > $base.aln.bam

    # Step 4: Index the final BAM file
    samtools index $base.aln.bam $base.aln.bam.bai

