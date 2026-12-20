#!/bin/bash

# Ab initio gene prediction using the model from the practical
augustus --species=E_coli_K12 ./ragtag_output/ragtag.scaffold.fasta > scaffold_1.gff

# Extract predicted transcript sequences
gffread scaffold_1.gff -g ./ragtag_output/ragtag.scaffold.fasta -w multi.fasta

# Assess genome completeness using BUSCO
busco -i ragtag_output/ragtag.scaffold.fasta -m geno -o busco_output --auto-lineage-prok -f

# Submit a selected predicted sequence to NCBI nucleotide BLAST manually.
