library(edgeR)
# Use the count matrix created by the exact test script
count_matrix <- read.delim('results/generated/count_matrix.tsv', row.names=1)
group <- factor(c('conA','conA','conB','conB'))
y <- DGEList(counts=count_matrix, group=group)
keep <- filterByExpr(y)
y <- y[keep,,keep.lib.sizes=FALSE]
y <- calcNormFactors(y)
design <- model.matrix(~0+group)
y <- estimateDisp(y, design)
y_glm <- glmQLFit(y, design)
BvsA <- makeContrasts(groupconB - groupconA, levels=design)
res <- glmQLFTest(y_glm, contrast=BvsA)
Ftest_table <- res$table
Ftest_table$FDR <- p.adjust(Ftest_table$PValue, method='BH')
up_Ftest <- subset(Ftest_table, logFC >= 1 & PValue <= 0.01)
down_Ftest <- subset(Ftest_table, logFC <= -1 & PValue <= 0.01)
print(nrow(up_Ftest)); print(nrow(down_Ftest))
write.table(Ftest_table, 'results/generated/QL_results.tsv', sep='\t', quote=FALSE, col.names=NA)
write.table(up_Ftest, 'results/generated/QL_up.tsv', sep='\t', quote=FALSE, col.names=NA)
write.table(down_Ftest, 'results/generated/QL_down.tsv', sep='\t', quote=FALSE, col.names=NA)
Ftest_table$color <- 'grey'
Ftest_table$color[Ftest_table$logFC >= 1 & Ftest_table$PValue <= 0.01] <- 'red'
Ftest_table$color[Ftest_table$logFC <= -1 & Ftest_table$PValue <= 0.01] <- 'blue'
Ftest_table$negLogP <- -log10(pmax(Ftest_table$PValue, .Machine$double.xmin))
png('results/generated/QL_volcano.png', width=1000, height=800)
plot(Ftest_table$logFC, Ftest_table$negLogP, pch=16, cex=0.6, col=Ftest_table$color,
 xlab='Log2 Fold Change', ylab='-Log10 P-value', main='Quasi-likelihood: conB vs conA')
abline(v=c(-1,1), lty=2)
abline(h=-log10(0.01), lty=2)
dev.off()
