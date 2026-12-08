# ChIP-seq Analysis of Escherichia coli

This project explores protein–DNA interaction sites across the *Escherichia coli* BW25113 genome through ChIP-seq peak calling, genomic annotation and de novo motif discovery.

## Dataset

Single-end sequencing reads from two samples (C and D), each with a matched ChIP and input control. Reference: *E. coli* BW25113 (NZ\_CP064677.1).

## Workflow

1. Align reads using BWA-MEM.
2. Convert, sort and index BAM files using SAMtools.
3. Call enriched regions using MACS2 with matched input controls (nominal p-value cutoff 0.001).
4. Visualize ChIP signal and called peaks using IGV.
5. Merge nearby Sample C peaks using HOMER (500 bp distance).
6. Annotate original Sample C peaks using HOMER and identify nearby genes using BEDTools.
7. Extract peak sequences and discover DNA motifs using MEME.

## Tools

BWA, SAMtools, MACS2, IGV, HOMER, BEDTools and MEME Suite.

## Execution

Run from the project root in Linux or WSL after preparing the input files.

```bash
conda env create -f environment.yml
conda activate chipseq
bash scripts/01\_alignment\_peak\_calling.sh
bash scripts/02\_peak\_annotation\_motif.sh
```

Sample D uses `--nomodel --extsize 147`, an assumed fragment length from the practical. Sample C uses the default model. The original installation-specific MACS2 compatibility workaround is not required in a compatible environment.

## Results

### ChIP-seq peak visualization

At approximately 1.58 Mb, Sample C shows enrichment with MACS2-called peaks.

!\[Sample C peaks](results/sample\_C\_peaks.png)

At approximately 2.788 Mb, one called peak is visible for Sample C and two for Sample D. This is a descriptive comparison, not a differential binding test.

!\[Sample C and D peaks](results/sample\_C\_D\_peaks.png)

### Peak annotation

Sample C peak Sorted\_C\_peak\_2 (17007–17526) overlaps the annotated gene IVL04\_RS00085 (17488–18655). Proximity or overlap alone does not establish regulation.

### Motif discovery

MEME analyzed 993 Sample C peak sequences spanning 541,509 bp and reported three candidate motifs.

|Motif|E-value|Sites|Width|
|-|-:|-:|-:|
|1|7.8e-16|8|50 bp|
|2|1.6e-15|11|50 bp|
|3|1.0e-14|8|50 bp|

!\[MEME motif discovery](results/meme\_motifs.png)

These motifs represent candidate sequence patterns associated with enriched regions.



