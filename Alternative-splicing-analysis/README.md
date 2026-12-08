# Alternative Splicing Analysis

Annotation-guided analysis of exon and splice-junction features in wild-type and mutant *Saccharomyces cerevisiae* RNA-seq samples using HISAT2, SAMtools and SGSeq.

## Dataset and Alignment

Single-end RNA-seq data from *Saccharomyces cerevisiae*, aligned to the S288C R64 reference genome (NCBI assembly GCF_000146045.2).

| FASTQ file | HISAT2 alignment rate |
|---|---:|
| conA_rep1.fq | 96.05% |
| conA_rep2.fq | 96.44% |
| conB_rep1.fq | 96.23% |
| conB_rep2.fq | 96.14% |

All four samples achieved an overall alignment rate above 96%.

## Workflow

1. Build the HISAT2 reference genome index and align reads.
2. Convert SAM files to BAM, sort and index with SAMtools.
3. Retrieve BAM information using `getBamInfo()`.
4. Import GTF annotation using `importTranscripts()` and `convertToTxFeatures()`.
5. Quantify annotated splice features using `analyzeFeatures()`.
6. Visualize splice graphs, feature expression and coverage across WT and mutant samples.

## Tools

HISAT2, SAMtools, R, SGSeq and SummarizedExperiment.

## Execution

Run from this project directory in Linux or WSL. Place input files in `data/` and reference files in `reference/` as described in their README files.

```bash
conda env create -f environment.yml
conda activate alternative-splicing
bash scripts/01_align.sh
Rscript scripts/02_SGSeq_analysis.R
```

## Results

### Feature expression: YAL030W

Two exon features (E1 and E2) are connected by junction J1. WT1 shows the highest displayed junction expression and Mut1 the lowest.

![YAL030W features](results/original/YAL030W_features.png)

### Gene ID 500

A single annotated exon with varying coverage across the four samples.

![Gene 500](results/original/gene_500_coverage.png)

### Gene ID 1653

Three annotated exon features with different coverage patterns across samples.

![Gene 1653](results/original/gene_1653_coverage.png)

### Gene ID 1715 (YER044C-A)

Two annotated exon features and a junction on the negative strand. Coverage is concentrated around E2 in WT1, WT2 and Mut1, while Mut2 also shows coverage across E1.

![Gene 1715](results/original/gene_1715_coverage.png)

Coverage panels are ordered WT1, WT2, Mut1 and Mut2. The observed differences in junction expression and read coverage provide an exploratory view of splice-feature usage; statistical differential splicing was not tested.

The figures show previously generated results. The revised scripts have not been rerun on the original sequencing data.
