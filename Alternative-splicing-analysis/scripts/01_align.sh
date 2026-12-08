#!/bin/bash
set -e

# Create output folders
mkdir -p work/index work/sam work/bam work/logs

# Build HISAT2 index
hisat2-build reference/GCF_000146045.2_R64_genomic.fna work/index/Hisat_index

# Align single-end reads
hisat2 -x work/index/Hisat_index -U data/conA_rep1.fq -S work/sam/A_1.sam 2>work/logs/A_1.txt
hisat2 -x work/index/Hisat_index -U data/conA_rep2.fq -S work/sam/A_2.sam 2>work/logs/A_2.txt
hisat2 -x work/index/Hisat_index -U data/conB_rep1.fq -S work/sam/B_1.sam 2>work/logs/B_1.txt
hisat2 -x work/index/Hisat_index -U data/conB_rep2.fq -S work/sam/B_2.sam 2>work/logs/B_2.txt

# Convert SAM to BAM, sort and index each sample
for sample in A_1 A_2 B_1 B_2
do
    samtools view -bS work/sam/${sample}.sam -o work/bam/${sample}.bam
    samtools sort work/bam/${sample}.bam -o work/bam/${sample}.sorted.bam
    samtools index work/bam/${sample}.sorted.bam
done
