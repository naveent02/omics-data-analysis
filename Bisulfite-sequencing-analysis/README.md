# Bisulfite Sequencing Analysis

This workflow identifies and quantifies DNA methylation patterns from paired-end bisulfite sequencing data using Bismark and visualizes methylation at individual genomic positions using IGV.

## Dataset

* Paired-end reads: `R1.fastq.gz` and `R2.fastq.gz`
* Reference genome: `ref.fa`



## Tools and Technologies

* **Bismark:** Bisulfite alignment and methylation extraction
* **Bowtie2:** Read alignment within Bismark
* **SAMtools:** BAM sorting and indexing
* **IGV:** Visualization of alignments and methylation tracks

## Workflow

|Step|Description|
|-|-|
|Reference preparation|Generate bisulfite-converted reference indexes using Bismark.|
|Read alignment|Align paired-end reads using Bismark and Bowtie2.|
|BAM processing|Sort and index the BAM file using SAMtools for visualization.|
|Methylation extraction|Extract methylated and unmethylated cytosine calls from the original paired-end BAM.|
|Quality assessment|Examine position-wise methylation using the M-bias report.|
|Visualization|Inspect methylation and read alignments in IGV.|

## Script

|Script|Description|
|-|-|
|`scripts/01\_bisulfite\_analysis.sh`|Reference preparation, paired-end alignment, BAM sorting and indexing, and methylation extraction.|

## Results

### Alignment summary

|Metric|Value|
|-|-:|
|Total read pairs|46,363|
|Uniquely mapped read pairs|35,016|
|Read pairs without alignment|11,292|
|Ambiguous read pairs|55|
|Unique mapping efficiency|75.5%|

### Cytosine methylation

A total of 1,228,669 cytosine calls were analysed.

|Context|Methylated calls|Unmethylated calls|Methylation|
|-|-:|-:|-:|
|CpG|39,368|25,755|60.5%|
|CHG|1,166|312,255|0.4%|
|CHH|2,962|847,163|0.3%|

Methylation was predominantly observed in the CpG context, with much lower methylation in CHG and CHH contexts.

### IGV visualization

The bedGraph methylation track and sorted BAM alignment track were visualized against the reference genome.

!\[IGV methylation and alignment tracks](results/igv\_methylation\_tracks.png)

### CpG methylation at individual read positions

In IGV bisulfite CG mode, red and blue bases indicate methylated and unmethylated cytosines, respectively. Both states are visible across reads at the same genomic positions.

!\[IGV CpG methylation](results/igv\_cpg\_methylation.png)

## Running the workflow

Install Bismark, Bowtie2 and SAMtools in a Linux environment. Place the original `ref.fa`, `R1.fastq.gz` and `R2.fastq.gz` in the project root and run from that directory:

```bash
bash scripts/01\_bisulfite\_analysis.sh
```

The alignment and sorted BAM files are stored in `bismark\_output/`. The methylation extractor writes its reports and methylation files to the working directory by default.

For visualization, load `ref.fa`, the generated bedGraph file and the sorted BAM (with its index) into IGV. 

