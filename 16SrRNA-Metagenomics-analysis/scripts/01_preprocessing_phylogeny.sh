#!/usr/bin/env bash
set -euo pipefail
mkdir -p work/emp_data
cp data/sequences.fastq.gz data/barcodes.fastq.gz work/emp_data/
cd work

# Step 1 — Import multiplexed single-end reads
qiime tools import --type EMPSingleEndSequences --input-path emp_data --output-path emp-single-end-sequences.qza

# Step 2 — Demultiplex reads using barcode metadata
qiime demux emp-single --i-seqs emp-single-end-sequences.qza --m-barcodes-file ../data/sample-metadata.tsv --m-barcodes-column barcode-sequence --o-per-sample-sequences demux.qza --o-error-correction-details demux-details.qza

# Step 3 — Inspect sequencing quality
qiime demux summarize --i-data demux.qza --o-visualization demux.qzv

# Step 4 — DADA2 denoising and ASV inference
qiime dada2 denoise-single --i-demultiplexed-seqs demux.qza --p-trim-left 0 --p-trunc-len 120 --o-representative-sequences rep-seqs-dada2.qza --o-table table-dada2.qza --o-denoising-stats stats-dada2.qza --o-base-transition-stats base-transition-stats.qza
qiime metadata tabulate --m-input-file stats-dada2.qza --o-visualization stats-dada2.qzv

# Step 5 — Summarize ASV counts and representative sequences
qiime feature-table summarize --i-table table-dada2.qza --m-metadata-file ../data/sample-metadata.tsv --o-summary table-dada2.qzv --o-feature-frequencies feature-frequencies.qza --o-sample-frequencies sample-frequencies.qza
qiime feature-table tabulate-seqs --i-data rep-seqs-dada2.qza --o-visualization rep-seqs-dada2.qzv

# Step 6 — MAFFT alignment, masking, FastTree and rooting
qiime phylogeny align-to-tree-mafft-fasttree --i-sequences rep-seqs-dada2.qza --o-alignment aligned-rep-seqs.qza --o-masked-alignment masked-aligned-rep-seqs.qza --o-tree unrooted-tree.qza --o-rooted-tree rooted-tree.qza

# Step 7 — Export alignments and trees for external visualization
for artifact in aligned-rep-seqs masked-aligned-rep-seqs unrooted-tree rooted-tree; do
  qiime tools export --input-path "$artifact.qza" --output-path "$artifact"
done
