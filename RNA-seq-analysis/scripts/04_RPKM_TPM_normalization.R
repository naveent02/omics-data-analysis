# Choose input: FALSE = main RNA-seq counts; TRUE = separate normalization practical
standalone <- FALSE
dir.create('results/generated', recursive=TRUE, showWarnings=FALSE)
if (standalone) {
  counts <- read.delim('data/raw_count.txt')
  anno <- read.delim('data/Scer_annotation.txt', header=FALSE)
  colnames(anno) <- c('Chr','Feature','Start','End','Strand','Genes')
  anno$Length <- anno$End - anno$Start + 1
  anno$Length_kb <- anno$Length / 1000
  gene_length <- anno[,c('Genes','Length_kb')]
  # This input must contain one interval per gene.
  stopifnot(!anyDuplicated(gene_length$Genes), !anyDuplicated(counts$Genes),
            all(counts$Genes %in% gene_length$Genes))
  data <- merge(counts, gene_length, by='Genes')
  data <- data[,c('Genes','ConA_R1','ConA_R2','ConB_R1','ConB_R2','Length_kb')]
} else {
  count_data <- read.delim('results/generated/count_data.tsv')
  data <- data.frame(Genes=count_data$Geneid, count_data[,3:6], Length_kb=count_data$Length/1000)
}
stopifnot(all(is.finite(data$Length_kb)), all(data$Length_kb > 0), all(colSums(data[,2:5]) > 0))

# RPKM: normalize by library size first, then gene length
total_reads <- colSums(data[,2:5])
scaling_factor <- total_reads / 1000000
RPM <- data
for (i in 2:5) {
  RPM[,i] <- data[,i] / scaling_factor[i-1]
}
RPKM <- RPM
for (i in 2:5) {
  RPKM[,i] <- RPM[,i] / RPM$Length_kb
}
head(RPKM)
print(colSums(RPKM[,2:5]))

# TPM: normalize by gene length first, then total RPK
RPK <- data
for (i in 2:5) {
  RPK[,i] <- data[,i] / data$Length_kb
}
RPK_sum <- colSums(RPK[,2:5])
scaling_factor <- RPK_sum / 1000000
TPM <- RPK
for (i in 2:5) {
  TPM[,i] <- RPK[,i] / scaling_factor[i-1]
}
head(TPM)
print(colSums(TPM[,2:5])) # Each sample should sum to one million
if (standalone) {
  write.table(RPKM, 'results/generated/standalone_RPKM.tsv', sep='\t', row.names=FALSE, quote=FALSE)
  write.table(TPM, 'results/generated/standalone_TPM.tsv', sep='\t', row.names=FALSE, quote=FALSE)
} else {
  write.table(RPKM, 'results/generated/RPKM.tsv', sep='\t', row.names=FALSE, quote=FALSE)
  write.table(TPM, 'results/generated/TPM.tsv', sep='\t', row.names=FALSE, quote=FALSE)
  # Heatmap of candidate DEGs from the exact test
  library(pheatmap)
  up_et <- read.delim('results/generated/up_genes.tsv', row.names=1)
  down_et <- read.delim('results/generated/down_genes.tsv', row.names=1)
  deg_genes <- c(rownames(up_et), rownames(down_et))
  rpkm <- RPKM[,2:5]
  rownames(rpkm) <- RPKM$Genes
  log_rpkm_deg <- log2(rpkm[deg_genes,,drop=FALSE] + 1)
  log_rpkm_deg <- log_rpkm_deg[apply(log_rpkm_deg,1,sd)>0,,drop=FALSE]
  if (nrow(log_rpkm_deg)>1) {
    pheatmap(log_rpkm_deg, scale='row', cluster_rows=TRUE, cluster_cols=TRUE,
      show_rownames=FALSE, main='RPKM Heatmap of Differentially Expressed Genes',
      filename='results/generated/RPKM_heatmap.png', width=7, height=8)
  }
}
