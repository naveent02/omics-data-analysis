#!/usr/bin/env bash
set -euo pipefail
ref=reference/GCF_000146045.2_R64_genomic.fa
mkdir -p work/gatk

# Step 1 — Quality control with FastQC
fastqc data/conditionA_Rep2.fastq -o work/gatk

# Step 2 — Index the reference genome
bwa index "$ref"

# Step 3 — Align reads with BWA-MEM and read groups
bwa mem -R '@RG\tID:Flowcell.Lane\tSM:conditionA_Rep2\tPL:ILLUMINA\tLB:LibraryName' "$ref" data/conditionA_Rep2.fastq > work/gatk/conditionA_Rep2.sam

# Step 4 — Convert SAM to BAM
samtools view -bS work/gatk/conditionA_Rep2.sam > work/gatk/conditionA_Rep2.bam

# Step 5 — Sort and index BAM
samtools sort work/gatk/conditionA_Rep2.bam -o work/gatk/conditionA_Rep2.sorted.bam
samtools index work/gatk/conditionA_Rep2.sorted.bam

# Step 6 — Prepare reference dictionary and FASTA index
gatk CreateSequenceDictionary -R "$ref"
samtools faidx "$ref"

# Step 7 — Mark duplicate reads
picard MarkDuplicates I=work/gatk/conditionA_Rep2.sorted.bam O=work/gatk/conditionA_Rep2_markdup.bam M=work/gatk/marked_dup_metrics.txt
samtools index work/gatk/conditionA_Rep2_markdup.bam
# Use duplicate-marked reads consistently (unlike the original practical).
bam=work/gatk/conditionA_Rep2_markdup.bam

# Step 8 — Initial HaplotypeCaller
gatk HaplotypeCaller -I "$bam" -R "$ref" -O work/gatk/conA_variants.vcf
# Bootstrap BQSR as in the practical; independent known sites are preferable.

# Step 9 — Base Quality Score Recalibration (BQSR)
gatk BaseRecalibrator -I "$bam" -R "$ref" --known-sites work/gatk/conA_variants.vcf -O work/gatk/BQSR_out_conA.table

# Step 10 — Apply BQSR and index recalibrated BAM
gatk ApplyBQSR -I "$bam" -R "$ref" -bqsr work/gatk/BQSR_out_conA.table -O work/gatk/conA_BQSR_applied_reads.bam
samtools index work/gatk/conA_BQSR_applied_reads.bam

# Step 11 — Final HaplotypeCaller
gatk HaplotypeCaller -R "$ref" -I work/gatk/conA_BQSR_applied_reads.bam -O work/gatk/conA_variants_final.vcf

# Step 12 — Variant filtration
gatk VariantFiltration -R "$ref" -V work/gatk/conA_variants_final.vcf --filter-expression 'QD < 10.0' --filter-name LowQD --filter-expression 'FS > 60.0' --filter-name HighFS --filter-expression 'MQ < 40.0' --filter-name LowMQ --filter-expression 'MQRankSum < -12.5' --filter-name LowMQRankSum -O work/gatk/conA_variants_final.filtered.vcf
