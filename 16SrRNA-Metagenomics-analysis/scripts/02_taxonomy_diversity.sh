#!/usr/bin/env bash
set -euo pipefail
cd work
metadata=../data/sample-metadata.tsv
# Step 8 — SILVA taxonomic classification
qiime feature-classifier classify-sklearn --i-classifier ../reference/SILVA144.qza --i-reads rep-seqs-dada2.qza --o-classification taxonomy.qza
qiime metadata tabulate --m-input-file taxonomy.qza --o-visualization taxonomy.qzv
# Step 9 — Taxonomic composition
qiime taxa barplot --i-table table-dada2.qza --i-taxonomy taxonomy.qza --m-metadata-file "$metadata" --o-visualization taxa-bar-plots.qzv
# Step 10 — Alpha rarefaction (own practical: 4000; companion: 9820)
qiime diversity alpha-rarefaction --i-table table-dada2.qza --i-phylogeny rooted-tree.qza --p-max-depth "${MAX_DEPTH:-4000}" --m-metadata-file "$metadata" --o-visualization alpha-rarefaction.qzv
# Step 11 — Core alpha and beta diversity (own practical: 1103; companion: 897)
qiime diversity core-metrics-phylogenetic --i-phylogeny rooted-tree.qza --i-table table-dada2.qza --p-sampling-depth "${DEPTH:-1103}" --m-metadata-file "$metadata" --output-dir core-metrics-results
# Step 12 — Alpha diversity group significance
for metric in faith_pd evenness shannon; do
  qiime diversity alpha-group-significance --i-alpha-diversity "core-metrics-results/${metric}_vector.qza" --m-metadata-file "$metadata" --o-visualization "core-metrics-results/${metric}-group-significance.qzv"
done
# Step 13 — Beta diversity group significance
for metric in unweighted_unifrac bray_curtis; do
  qiime diversity beta-group-significance --i-distance-matrix "core-metrics-results/${metric}_distance_matrix.qza" --m-metadata-file "$metadata" --m-metadata-column body-site --p-pairwise --o-visualization "core-metrics-results/${metric}-body-site.qzv"
done
qiime diversity beta-group-significance --i-distance-matrix core-metrics-results/unweighted_unifrac_distance_matrix.qza --m-metadata-file "$metadata" --m-metadata-column subject --p-pairwise --o-visualization core-metrics-results/unweighted-unifrac-subject.qzv
# Step 14 — Emperor PCoA with time metadata
for metric in unweighted_unifrac bray_curtis; do
  qiime emperor plot --i-pcoa "core-metrics-results/${metric}_pcoa_results.qza" --m-metadata-file "$metadata" --p-custom-axes days-since-experiment-start --o-visualization "core-metrics-results/${metric}-time.qzv"
done
