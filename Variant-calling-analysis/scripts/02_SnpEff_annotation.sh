#!/usr/bin/env bash
set -euo pipefail
mkdir -p work/annotation
vcf=${1:-work/gatk/conA_variants_final.filtered.vcf}
db=R64-1-1.99

# Step 1 — Inspect VCF header
bcftools view -h "$vcf" | grep -E '^##(reference|contig|source)'

# Step 2 — Download and inspect SnpEff database
snpEff download "$db"
snpEff dump "$db" > work/annotation/database.txt
# Check reference assembly and chromosome mapping before annotation.

# Step 3 — Rename chromosomes to match the database
bcftools annotate --rename-chrs reference/chr_map.txt -O v -o work/annotation/conA_renamed.vcf "$vcf"

# Step 4 — Functional annotation with SnpEff
snpEff -stats work/annotation/conA_snpEff_summary.html "$db" work/annotation/conA_renamed.vcf > work/annotation/conA_annotated.vcf

# Step 5 — Validate annotation and chromosome names
bcftools view -h work/annotation/conA_annotated.vcf | grep 'ID=ANN'
if grep -q 'ERROR_CHROMOSOME_NOT_FOUND' work/annotation/conA_annotated.vcf; then
  echo 'Chromosome mismatch: check chr_map.txt' >&2; exit 1
fi

# Step 6 — Extract ANN information
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/ANN\n' work/annotation/conA_annotated.vcf > work/annotation/conA_annotation.txt

# Step 7 — Extract HIGH-impact variants
awk -F '\t' '$6 ~ /\|HIGH\|/' work/annotation/conA_annotation.txt > work/annotation/conA_HIGH_impact.txt

# Step 8 — Extract missense variants
awk -F '\t' '$6 ~ /missense_variant/' work/annotation/conA_annotation.txt > work/annotation/conA_missense.txt
