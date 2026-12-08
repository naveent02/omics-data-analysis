#!/usr/bin/env bash
set -euo pipefail
ref=reference/E.coli_BW25113.fasta

peaks=work/SampleC/Sorted_C_peaks.narrowPeak
# Step 1 — Merge nearby Sample C peaks
mergePeaks "$peaks" -d 500 > work/merge500.txt
# Step 2 — Annotate original Sample C peaks
annotatePeaks.pl "$peaks" "$ref" -gff reference/E.coli_BW25113_annotation.gff > work/annotated_peaks.tsv
# Step 3 — Sort peaks and annotation for BEDTools closest
bedtools sort -i "$peaks" > work/C_sorted.bed
bedtools sort -i reference/E.coli_BW25113_annotation.bed > work/annotation_sorted.bed
# Step 4 — Identify closest features and retain gene rows (original 8-column BED layout)
bedtools closest -a work/C_sorted.bed -b work/annotation_sorted.bed | awk -F '\t' '$18 == "gene"' > work/C_closest_genes.bed
# Step 5 — Extract DNA sequences from original peaks
bedtools getfasta -fi "$ref" -bed "$peaks" -fo work/seq.fasta
# Step 6 — Discover three DNA motifs
meme work/seq.fasta -dna -nmotifs 3 -oc work/meme_out
