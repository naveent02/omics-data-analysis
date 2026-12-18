# Single-cell RNA-seq Analysis

This workflow explores human peripheral blood mononuclear cell (PBMC) gene expression using Seurat, including quality control, normalization, dimensionality reduction, graph-based clustering, marker identification and cell-type annotation.

## Dataset

The PBMC3k 10x Genomics count matrix contains 2,700 cells and 13,714 genes after initial Seurat object creation. After quality filtering, 2,638 cells were retained.

## Tools

- R, Seurat (v5-compatible workflow)
- dplyr, ggplot2, patchwork

## Workflow

| Step | Method |
|---|---|
| Quality control | Retain genes detected in at least 3 cells; retain cells with >200 and <2,500 detected genes and <5% mitochondrial counts |
| Normalization | LogNormalize, scale factor 10,000 |
| Feature selection | VST, 2,000 highly variable genes |
| Scaling and PCA | Scale all genes; PCA on variable genes |
| Clustering | Shared nearest-neighbor graph, PCs 1–10, Louvain, resolution 0.5 |
| Visualization | PCA and UMAP |
| Marker identification | FindMarkers and FindAllMarkers, Wilcoxon rank-sum test |
| Annotation | Known immune-cell marker expression |

## Results

### Quality control

The QC plots show detected genes, total UMI counts and mitochondrial expression. Gene counts and UMI counts show a strong positive correlation (0.95). Filtering retained 2,638 of 2,700 cells.

![QC violin plots](results/qc_violin.png)

![QC scatter plots](results/qc_scatter.png)

### Feature selection and dimensionality reduction

A total of 2,000 highly variable genes were selected. PCA summarized major expression patterns, and the first 10 PCs were used for clustering and UMAP.

![PCA](results/pca.png)

![PC1 heatmap](results/pc1_heatmap.png)

![Elbow plot](results/elbow_plot.png)

### Graph-based clustering

Louvain clustering identified nine clusters at resolution 0.5, with a reported modularity of 0.8728.

![UMAP clusters](results/umap_clusters.png)

### Marker gene identification

Cluster 2 showed elevated IL32, LTB, CD3D and IL7R relative to the remaining cells. FCGR3A, IFITM3, CFD and CD68 distinguished cluster 5 from clusters 0 and 3. MS4A1 and CD79A were strongly expressed in cluster 3, supporting its B-cell identity.

![B-cell marker expression](results/b_cell_markers.png)

![Raw marker counts](results/raw_marker_counts.png)

![Marker expression across UMAP](results/marker_feature_plot.png)

The heatmap displays up to ten positive markers per cluster after filtering for average log2 fold change greater than 1.

![Cluster marker heatmap](results/marker_heatmap.png)

### Cell-type annotation

| Cluster | Cell type | Representative markers |
|---|---|---|
| 0 | Naive CD4 T | CCR7, LEF1 |
| 1 | CD14+ monocytes | CD14, S100A8, S100A9 |
| 2 | Memory CD4 T | IL7R, IL32 |
| 3 | B cells | MS4A1, CD79A |
| 4 | CD8 T | CD8A, CCL5 |
| 5 | FCGR3A+ monocytes | FCGR3A, IFITM3 |
| 6 | NK cells | GNLY, NKG7, PRF1 |
| 7 | Dendritic cells | FCER1A, CD1C |
| 8 | Platelets | PPBP, PF4, GP9 |

![Annotated UMAP](results/umap_cell_types.png)

## Execution

Install the required R packages:

```r
install.packages(c("Seurat", "dplyr", "ggplot2", "patchwork"))
```

Place the 10x count matrix in `data/pbmc3k/`. Open the project root as the working directory in RStudio and run `scripts/01_seurat_analysis.R` section by section. Plots are displayed interactively. The `results/` directory contains figures extracted from the original practical. Cluster numbers can change between runs; verify marker expression and cluster identities before running the annotation section.

## Reference

[Seurat PBMC3k guided tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial)
