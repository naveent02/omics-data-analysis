#!/usr/bin/env bash
set -euo pipefail
ref=reference/GCF_000146045.2_R64_genomic.fa
bam=${1:-work/gatk/conditionA_Rep2.sorted.bam}
mkdir -p work/varscan

# Step 1 — Index reference FASTA
samtools faidx "$ref"

# Step 2 — Generate pileup with SAMtools
samtools mpileup -f "$ref" "$bam" > work/varscan/aln.raw.pileup

# Step 3 — Identify SNPs
varscan pileup2snp work/varscan/aln.raw.pileup > work/varscan/snp_list.tsv

# Step 4 — Identify indels
varscan pileup2indel work/varscan/aln.raw.pileup > work/varscan/indel_list.tsv

# Step 5 — Filter SNPs by minimum allele frequency
varscan pileup2snp work/varscan/aln.raw.pileup --min-var-freq 0.20 > work/varscan/freq_filtered_snps.tsv

# Step 6 — Filter SNPs by P-value
varscan pileup2snp work/varscan/aln.raw.pileup --p-value 0.1 > work/varscan/pvalue_filtered_snps.tsv
