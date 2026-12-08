# Load SGSeq
library(SGSeq)
library(SummarizedExperiment)

# Create output directory
dir.create("results/generated", recursive = TRUE, showWarnings = FALSE)

# Sample information
file_bam <- c("work/bam/A_1.sorted.bam", "work/bam/A_2.sorted.bam",
              "work/bam/B_1.sorted.bam", "work/bam/B_2.sorted.bam")
sample_name <- c("WT1", "WT2", "Mut1", "Mut2")
v <- data.frame(sample_name, file_bam)
print(v)

# Retrieve BAM information
bam_info <- getBamInfo(v)
print(bam_info)

# Import transcript annotation
transcripts <- importTranscripts(file = "reference/GCF_000146045.2_R64_genomic.gtf")
tx_features <- convertToTxFeatures(transcripts)

# Quantify annotated splice features
AnaFeat <- analyzeFeatures(bam_info, features = tx_features)
head(rowRanges(AnaFeat))
colnames(assay(AnaFeat, "counts"))

# Save feature counts and analysis object
write.table(assay(AnaFeat, "counts"), "results/generated/feature_counts.tsv",
            sep = "\t", quote = FALSE, col.names = NA)
saveRDS(AnaFeat, "results/generated/AnaFeat.rds")

# Visualize exon and junction features for YAL030W
png("results/generated/YAL030W_features.png", width = 1200, height = 900, res = 120)
plotFeatures(AnaFeat, geneName = "YAL030W")
dev.off()

# Splice graph and coverage for three selected genes
for (gene in c(500, 1653, 1715)) {
    png(paste0("results/generated/gene_", gene, "_coverage.png"),
        width = 1200, height = 1200, res = 120)
    par(mfrow = c(5, 1), mar = c(1, 3, 1, 1))
    plotSpliceGraph(rowRanges(AnaFeat), geneID = gene, toscale = "none",
                    color_novel = "red")
    for (j in 1:4) {
        plotCoverage(AnaFeat[, j], geneID = gene, toscale = "none")
    }
    dev.off()
}
