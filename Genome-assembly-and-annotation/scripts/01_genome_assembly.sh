#!/bin/bash

# Quality control of paired-end reads
fastqc SR1.fastq SR2.fastq

# De novo genome assembly using Velvet (k-mer size 31)
velveth Assembly_step1 31 -shortPaired -fastq -separate SR1.fastq SR2.fastq
velvetg Assembly_step1 -cov_cutoff 5 -unused_reads yes

# Count assembled contigs and assess assembly quality
grep -c '^>' ./Assembly_step1/contigs.fa
quast.py -o quast_contigs ./Assembly_step1/contigs.fa

# Reference-guided correction and scaffolding using RagTag
ragtag.py correct GCA_014131755.1_ASM1413175v1_genomic.fna ./Assembly_step1/contigs.fa
ragtag.py scaffold GCA_014131755.1_ASM1413175v1_genomic.fna ./ragtag_output/ragtag.correct.fasta

# Assess scaffold quality
quast.py -o quast_scaffolds ./ragtag_output/ragtag.scaffold.fasta
