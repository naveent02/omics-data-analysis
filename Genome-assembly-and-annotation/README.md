# Genome Assembly and Annotation Pipeline

This workflow performs de novo assembly of paired-end sequencing reads using Velvet, followed by reference-guided correction and scaffolding using RagTag, gene prediction, sequence extraction and genome completeness assessment.

## Tools

FastQC, Velvet, QUAST, RagTag, AUGUSTUS, GFFread, BUSCO and NCBI BLAST.

## Workflow

|Step|Tool|Purpose|
|-|-|-|
|1|FastQC|Assess raw read quality|
|2|Velvet|Assemble paired-end reads using k-mer size 31 and coverage cutoff 5|
|3|QUAST|Assess contig quality|
|4|RagTag|Correct and scaffold contigs using reference GCA\_014131755.1|
|5|QUAST|Assess scaffold quality|
|6|AUGUSTUS|Predict genes using the E\_coli\_K12 model|
|7|GFFread|Extract predicted transcript sequences|
|8|BUSCO|Assess conserved bacterial gene completeness|
|9|NCBI BLAST|Compare a selected predicted sequence against nucleotide sequences|

## Scripts

|Script|Description|
|-|-|
|[01\_genome\_assembly.sh](scripts/01_genome_assembly.sh)|Read QC, de novo assembly, reference-guided scaffolding and QUAST assessment.|
|[02\_genome\_annotation.sh](scripts/02_genome_annotation.sh)|Gene prediction, transcript extraction and BUSCO assessment.|

## Results

### Assembly quality before and after scaffolding

QUAST statistics use sequences of at least 500 bp unless indicated otherwise.

|Metric|Velvet contigs|RagTag scaffolds|
|-|-:|-:|
|Number of sequences (>=500 bp)|878|113|
|Number of sequences (all)|1,686|535|
|Total length (>=500 bp)|6,002,093 bp|6,182,726 bp|
|Largest sequence|63,467 bp|5,757,150 bp|
|N50|12,014 bp|5,757,150 bp|
|L50|152|1|
|GC content|42.97%|42.95%|
|N bases|0|115,100|

Reference-guided scaffolding increased sequence continuity. 

**Contig Nx plot**

!\[Contig Nx](results/contigs\_nx.png)

**Scaffold Nx plot**

!\[Scaffold Nx](results/scaffolds\_nx.png)

### BUSCO completeness

BUSCO 6.0.0, bacteria\_odb12, 116 ortholog groups.

|Category|Count|Percentage|
|-|-:|-:|
|Complete|108|93.1%|
|Complete single-copy|105|90.5%|
|Complete duplicated|3|2.6%|
|Fragmented|6|5.2%|
|Missing|2|1.7%|

The scaffolded assembly contains most conserved genes expected for the selected bacterial lineage. BUSCO used Prodigal in prokaryotic genome mode, independently of the AUGUSTUS annotation.

### BLAST result

A selected 306 bp predicted sequence matched *Bacteroides thetaiotaomicron* strains with 100% identity and 100% query coverage (E-value 9e-157). This supports similarity of the queried sequence, not definitive identification of the entire genome or strain.

## Running the workflow

Install the tools in a Conda environment:

```bash
conda install -c conda-forge -c bioconda fastqc velvet quast augustus gffread ragtag busco -y
```

See [input data instructions](data/README.md). Run from the project root:

```bash
bash scripts/01\_genome\_assembly.sh
bash scripts/02\_genome\_annotation.sh
```

For the final manual BLAST step, use a selected sequence from `multi.fasta` in [NCBI nucleotide BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastn&PAGE_TYPE=BlastSearch).

