# Variant Calling and Functional Annotation

## Overview

This project demonstrates a reference-based variant calling and functional annotation workflow using a single FASTQ file from *Saccharomyces cerevisiae* for practical training. Genetic variants are identified using GATK HaplotypeCaller and VarScan, followed by functional annotation of GATK variants using SnpEff.

## Dataset

Single-end yeast sequencing data aligned to the S288C R64 reference genome (NCBI assembly GCF\_000146045.2). SnpEff database: R64-1-1.99.

## Workflow

### GATK variant calling

1. Assess read quality using FastQC.
2. Index the reference and align reads using BWA-MEM with read groups.
3. Convert, sort and index BAM files using SAMtools.
4. Prepare the reference dictionary and mark duplicates using Picard.
5. Perform initial variant calling, base quality score recalibration (BQSR) and final variant calling using GATK.
6. Flag variants using hard-filter thresholds: QD < 10, FS > 60, MQ < 40 and MQRankSum < -12.5.

### SnpEff functional annotation

1. Inspect VCF records and reference compatibility.
2. Match chromosome names using BCFtools.
3. Annotate variants using SnpEff and generate an HTML summary.
4. Extract ANN fields, HIGH-impact and missense candidates.

### VarScan variant calling

1. Generate a pileup from the sorted BAM using SAMtools.
2. Identify SNPs and indels using `pileup2snp` and `pileup2indel`.
3. Generate separate SNP lists using a minimum allele frequency of 20% and a P-value threshold of 0.1.

## Tools

FastQC, BWA, SAMtools, Picard, GATK, BCFtools, SnpEff, VarScan and Bash.

## Execution

Run from the project root in Linux or WSL. Prepare the input FASTQ, reference FASTA and verified chromosome mapping as described in `data/README.md` and `reference/README.md`.

```bash
conda env create -f environment.yml
conda activate variant-calling
bash scripts/01\\\_GATK\\\_variant\\\_calling.sh
bash scripts/02\\\_SnpEff\\\_annotation.sh
bash scripts/03\\\_VarScan\\\_variant\\\_calling.sh
```

## Results

### Variant distribution

The recorded SnpEff summary reported 8,805 processed variants, dominated by SNPs (8,309), with 273 insertions and 223 deletions.

!\[Variant types](results/variant\_types.png)

### Functional impact

Most predicted effects were MODIFIER (87.61%), followed by LOW (8.14%), MODERATE (3.96%) and HIGH (0.289%). The 175 HIGH-impact annotations are candidate effects, not necessarily 175 distinct variants. SnpEff reported 2,105 warnings and zero errors; warnings require review.

!\[Functional impact](results/functional\_impact.png)

The continuation analysis identified a synonymous C>T substitution in GDH3 (YAL062W) at chromosome I:32145, with predicted protein change p.Ala193Ala. Missense and frameshift candidates were also extracted.

### VarScan

The practical identified SNPs and indels with varying allele frequencies and generated separate frequency-filtered and P-value-filtered SNP lists. No complete variant counts or formal concordance comparison with GATK were recorded.

