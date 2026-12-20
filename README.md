# Omics Data Analysis

Bioinformatics workflows for the analysis and interpretation of high-throughput biological data, focusing on genomics, transcriptomics, epigenomics and metagenomics.

## Projects

| Project | Description |
|---|---|
| [RNA-seq Analysis](./RNA-seq-analysis) | Quality control, sequence alignment, gene quantification, differential gene expression, functional enrichment and expression normalization. |
| [Alternative Splicing Analysis](./Alternative-splicing-analysis) | Splice-aware alignment, splice-feature quantification, splice graph visualization and comparative read coverage analysis. |
| [Variant Calling and Annotation](./Variant-calling-analysis) | Reference-based alignment, SNP and indel detection using GATK and VarScan, variant filtration and functional annotation using SnpEff. |
| [ChIP-seq Analysis](./ChIP-seq-analysis) | Reference-based alignment, peak calling, peak annotation, genomic visualization and de novo motif discovery. |
| [16S rRNA Metagenomics Analysis](./16SrRNA-Metagenomics-analysis) | Sequence quality filtering, ASV generation, taxonomic classification, phylogenetic analysis, alpha and beta diversity, and differential abundance analysis. |
| [Single-cell RNA-seq Analysis](./Single-cell-RNA-seq-analysis) | Quality control, normalization, PCA, UMAP, clustering, marker gene identification and cell-type annotation using Seurat. |
| [Bisulfite Sequencing Analysis](./Bisulfite-sequencing-analysis) | Paired-end bisulfite read alignment, DNA methylation extraction, M-bias assessment and methylation visualization using Bismark and IGV. |
| [Genome Assembly and Annotation](./Genome-assembly-and-annotation) | De novo genome assembly, reference-guided scaffolding, gene prediction and genome completeness assessment using Velvet, RagTag, AUGUSTUS and BUSCO. |

## Tools and Technologies

- **Programming:** R, Bash
- **Quality Control:** FastQC
- **Sequence Alignment:** Bowtie2, HISAT2, BWA
- **Alignment Processing:** SAMtools
- **Gene Quantification:** Rsubread (featureCounts)
- **Differential Expression:** edgeR
- **Alternative Splicing:** SGSeq
- **Functional Enrichment:** g:Profiler
- **Variant Calling:** GATK, VarScan
- **Variant Processing and Annotation:** BCFtools, SnpEff
- **Peak Calling:** MACS2
- **Peak Annotation and Genomic Interval Analysis:** HOMER, BEDTools
- **Motif Discovery:** MEME Suite
- **Genome Visualization:** IGV
- **Metagenomics:** QIIME 2, DADA2
- **Taxonomic Classification:** SILVA
- **Phylogenetic Analysis:** MAFFT, FastTree
- **Differential Abundance:** ANCOM-BC
- **Data Visualization:** ggplot2, pheatmap, Emperor
- **Single-cell RNA-seq Analysis:** Seurat
- **Bisulfite Sequencing Analysis:** Bismark
- **Genome Assembly and Annotation:** Velvet, QUAST, RagTag, AUGUSTUS, GFFread, BUSCO

## Repository Organization

Each project includes:

- Analysis scripts
- Workflow and methodology
- Software dependencies
- Results and visualizations
- Instructions for execution and reproducibility
