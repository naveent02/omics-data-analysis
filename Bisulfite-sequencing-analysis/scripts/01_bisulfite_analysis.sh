#!/bin/bash

# Prepare the reference genome
mkdir -p bismark_genome
cp ref.fa bismark_genome/
bismark_genome_preparation bismark_genome/

# Align paired-end bisulfite reads
mkdir -p bismark_output
bismark --bowtie2 -1 R1.fastq.gz -2 R2.fastq.gz -o bismark_output/ bismark_genome/

# Sort the BAM file for IGV visualization
samtools sort -o bismark_output/R1_bismark_bt2_pe.sorted.bam bismark_output/R1_bismark_bt2_pe.bam

# Index the sorted BAM file
samtools index bismark_output/R1_bismark_bt2_pe.sorted.bam

# Extract methylation from the original paired-end BAM
bismark_methylation_extractor --paired-end --bedGraph --counts bismark_output/R1_bismark_bt2_pe.bam
