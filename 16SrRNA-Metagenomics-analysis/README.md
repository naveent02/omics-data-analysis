# 16S rRNA Metagenomics Analysis

This project demonstrates a QIIME 2-based 16S rRNA amplicon sequencing workflow, from raw multiplexed reads to ASV inference, phylogenetic analysis, taxonomic profiling, microbial diversity and differential abundance analysis.

## Dataset

Single-end EMP-format sequencing data from two subjects across four body sites: gut, left palm, right palm and tongue.

## Workflow

1. Import and demultiplex raw reads using barcode metadata.
2. Assess quality and infer ASVs using DADA2 (120 bp truncation).
3. Summarize feature and sample frequencies.
4. Construct rooted and unrooted trees using MAFFT and FastTree.
5. Classify ASVs using SILVA 144 and visualize taxonomic composition.
6. Evaluate sequencing depth using alpha rarefaction.
7. Calculate alpha diversity (Faith's PD, Shannon, observed features and evenness).
8. Calculate beta diversity (Bray–Curtis, Jaccard and weighted/unweighted UniFrac) and visualize PCoA using Emperor.
9. Explore group differences using Kruskal–Wallis and PERMANOVA.
10. Compare gut microbial abundance between subjects using ANCOM-BC at ASV and genus levels.

## Tools

QIIME 2 (2026.7), DADA2, MAFFT, FastTree, SILVA 144, Emperor, ANCOM-BC, Bash.

## Scripts

|Script|Purpose|
|-|-|
|`01\_preprocessing\_phylogeny.sh`|Imports and demultiplexes reads, performs DADA2 denoising, summarizes ASVs and constructs phylogenetic trees.|
|`02\_taxonomy\_diversity.sh`|Performs taxonomic classification, community profiling, alpha rarefaction, alpha and beta diversity analysis and significance testing.|
|`03\_differential\_abundance.sh`|Filters gut samples and performs ASV-level and genus-level ANCOM-BC analysis and result export.|

## Execution

Use Linux/WSL with the matching QIIME 2 distribution activated. See [input data](data/README.md) and [reference classifier](reference/README.md).

```bash
bash scripts/01\_preprocessing\_phylogeny.sh
bash scripts/02\_taxonomy\_diversity.sh
bash scripts/03\_differential\_abundance.sh
```

The main script retains the original practical's sampling depth of 1,103 and rarefaction maximum of 4,000. The companion practical used 897 and 9,820 respectively; to use those settings in a fresh work directory, run `DEPTH=897 MAX\_DEPTH=9820 bash scripts/02\_taxonomy\_diversity.sh` after preprocessing. Samples below the chosen depth are excluded from core metrics.

## Results

### ASV frequency distribution

DADA2 generated 770 ASVs of 120 bp across 34 samples, with 153,807 observations. Most ASVs had low frequencies, while a small subset was highly abundant.

!\[Frequency per sample](results/frequency\_per\_sample.png)

!\[Frequency per feature](results/frequency\_per\_feature.png)

### Phylogenetic analysis

Representative sequences were aligned using MAFFT, masked and used to construct a FastTree phylogeny. Rooted and unrooted Newick trees are exported by the first script.

### Taxonomic composition

!\[Genus composition](results/genus\_composition.png)

### Alpha rarefaction and diversity

&#x20;Faith's PD and Shannon diversity describe evolutionary breadth and richness/evenness respectively.

!\[Faith PD rarefaction](results/alpha\_rarefaction\_faith.png)

!\[Faith PD by body site](results/faith\_pd.png)

!\[Shannon diversity by body site](results/shannon\_diversity.png)

### Beta diversity and PCoA

The Bray–Curtis PCoA plot showed separation of gut microbial communities from palm and tongue communities, with overlap between palm sites. PERMANOVA indicated significant differences in microbial community composition (pseudo-F = 7.33, p = 0.001). These findings are exploratory because the dataset includes repeated samples from only two subjects.

!\[Bray Curtis PCoA](results/bray\_curtis\_pcoa.png)

### Differential abundance

ANCOM-BC was applied to unrarefied gut ASV counts to explore subject-associated differences.

!\[ASV differential abundance](results/asv\_differential\_abundance.png)

The workflow also includes genus-level differential abundance analysis. These comparisons describe the sampled subjects, not population-level effects.

## 

