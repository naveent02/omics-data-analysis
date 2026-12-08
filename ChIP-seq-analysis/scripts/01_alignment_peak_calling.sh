#!/usr/bin/env bash
set -euo pipefail
ref=reference/E.coli_BW25113.fasta
mkdir -p work
# Step 1 — Index reference genome
bwa index "$ref"
# Step 2 — Align ChIP and input reads
for sample in C_CHR1_R1 C_INR1_R1 D_CHR1_R1 D_INR1_R1; do
    bwa mem -t 4 "$ref" "data/SO_4933_${sample}.fastq.gz" > "work/$sample.sam"
    # Step 3 — Convert SAM to BAM
    samtools view -bS "work/$sample.sam" > "work/$sample.bam"
    # Step 4 — Sort BAM
    samtools sort -@ 4 "work/$sample.bam" -o "work/$sample.sorted.bam"
    # Step 5 — Index BAM
    samtools index "work/$sample.sorted.bam"
done
# Step 6 — MACS2 peak calling: Sample C
macs2 callpeak -t work/C_CHR1_R1.sorted.bam -c work/C_INR1_R1.sorted.bam -f BAM -g 4.6e6 --outdir work/SampleC -n Sorted_C -B -p 0.001
# Step 7 — MACS2 peak calling: Sample D (assumed fragment length)
macs2 callpeak -t work/D_CHR1_R1.sorted.bam -c work/D_INR1_R1.sorted.bam -f BAM -g 4.6e6 --outdir work/SampleD -n Sorted_D -B -p 0.001 --nomodel --extsize 147
# Step 8 — Load reference, bedGraph and narrowPeak files into IGV manually
