library(Rsubread)
library(edgeR)
library(gprofiler2)
library(ggplot2)
dir.create('results/generated', recursive=TRUE, showWarnings=FALSE)

# Count reads for all four samples
samples <- c('conA_rep1','conA_rep2','conB_rep1','conB_rep2')
out_FeatCount <- featureCounts(
  files = paste0('work/sam/', samples, '.sam'),
  annot.ext = 'reference/GCF_000146045.2_R64_genomic.gtf',
  isGTFAnnotationFile = TRUE,
  GTF.featureType = 'exon', GTF.attrType = 'gene_id',
  isPairedEnd = FALSE, strandSpecific = 0)
count_matrix <- out_FeatCount$counts
colnames(count_matrix) <- samples
write.table(count_matrix, 'results/generated/count_matrix.tsv', sep='\t', quote=FALSE, col.names=NA)
gene_info <- out_FeatCount$annotation
count_data <- data.frame(Geneid=rownames(count_matrix),
  Length=gene_info$Length[match(rownames(count_matrix), gene_info$GeneID)], count_matrix)
write.table(count_data, 'results/generated/count_data.tsv', sep='\t', quote=FALSE, row.names=FALSE)

# Filter, normalize and estimate dispersion
group <- factor(c('conA','conA','conB','conB'))
y <- DGEList(counts=count_matrix, group=group)
keep <- filterByExpr(y)
sum(keep)
y <- y[keep,,keep.lib.sizes=FALSE]
y <- calcNormFactors(y)
design1 <- model.matrix(~0+group)
y <- estimateDisp(y, design1)
DEet <- exactTest(y, pair=c('conA','conB'))
et_table <- DEet$table
et_table$FDR <- p.adjust(et_table$PValue, method='BH')
up_et <- subset(et_table, logFC >= 1 & PValue <= 0.001)
down_et <- subset(et_table, logFC <= -1 & PValue <= 0.001)
print(nrow(up_et)); print(nrow(down_et))
write.table(et_table, 'results/generated/exact_results.tsv', sep='\t', quote=FALSE, col.names=NA)
write.table(up_et, 'results/generated/up_genes.tsv', sep='\t', quote=FALSE, col.names=NA)
write.table(down_et, 'results/generated/down_genes.tsv', sep='\t', quote=FALSE, col.names=NA)

# Volcano plot (original nominal P-value cutoff)
et_table$color <- 'grey'
et_table$color[et_table$logFC >= 1 & et_table$PValue <= 0.001] <- 'red'
et_table$color[et_table$logFC <= -1 & et_table$PValue <= 0.001] <- 'blue'
et_table$negLogP <- -log10(pmax(et_table$PValue, .Machine$double.xmin))
png('results/generated/exact_volcano.png', width=1000, height=800)
plot(et_table$logFC, et_table$negLogP, pch=16, cex=0.6, col=et_table$color,
 xlab='Log2 Fold Change', ylab='-Log10 P-value', main='Volcano Plot: conB vs conA')
abline(v=c(-1,1), lty=2)
abline(h=-log10(0.001), lty=2)
dev.off()

# GO enrichment of upregulated genes (internet required)
up_classic <- data.frame(up_et)
up_classic$Genes <- rownames(up_classic)
if (nrow(up_classic) > 0) {
  res_up <- gost(query=up_classic$Genes, organism='scerevisiae',
    exclude_iea=TRUE, correction_method='bonferroni', sources='GO:BP')
  if (!is.null(res_up) && nrow(res_up$result) > 0) {
    df_GO <- res_up$result
    saveRDS(res_up, 'results/generated/GO_results.rds')
    top_10 <- head(df_GO[order(df_GO$p_value),], 10)
    top_10$negLogP <- -log10(pmax(top_10$p_value, .Machine$double.xmin))
    p <- ggplot(top_10, aes(x=negLogP, y=reorder(term_name, negLogP))) +
      geom_col(fill='pink', width=0.75) +
      geom_point(aes(size=intersection_size), color='blue') +
      labs(title='Top 10 GO Enriched Biological Processes', x='-log10(adjusted P-value)',
           y='GO Biological Process', size='Gene Count') + theme_bw()
    ggsave('results/generated/GO_enrichment.png', p, width=10, height=6)
  }
}
