#!/usr/bin/env bash
set -euo pipefail
cd work
# Step 15 — Retain gut samples (unrarefied counts)
qiime feature-table filter-samples --i-table table-dada2.qza --m-metadata-file ../data/sample-metadata.tsv --p-where "[body-site]='gut'" --o-filtered-table gut-table.qza
# Step 16 — ASV-level ANCOM-BC
qiime composition ancombc --i-table gut-table.qza --m-metadata-file ../data/sample-metadata.tsv --p-formula subject --o-differentials ancombc-subject.qza
qiime composition da-barplot --i-data ancombc-subject.qza --o-visualization da-barplot-subject.qzv
# Step 17 — Collapse to genus (rank 7 for the reported SILVA hierarchy)
qiime taxa collapse --i-table gut-table.qza --i-taxonomy taxonomy.qza --p-level 7 --o-collapsed-table gut-table-l7.qza
# Step 18 — Genus-level ANCOM-BC (companion practical extension)
qiime composition ancombc --i-table gut-table-l7.qza --m-metadata-file ../data/sample-metadata.tsv --p-formula subject --o-differentials l7-ancombc-subject.qza
qiime composition da-barplot --i-data l7-ancombc-subject.qza --o-visualization l7-da-barplot-subject.qzv
# Step 19 — Export effect sizes and adjusted p-values
qiime tools export --input-path l7-ancombc-subject.qza --output-path ancombc-genus-export

