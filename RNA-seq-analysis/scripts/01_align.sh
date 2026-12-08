#!/usr/bin/env bash
set -euo pipefail
mkdir -p work/index work/sam work/fastqc work/logs
samples=(conA_rep1 conA_rep2 conB_rep1 conB_rep2)
reads=()
for s in "${samples[@]}"; do
  f="data/$s.fq.gz"; [[ -f "$f" ]] || f="data/$s.fq"
  [[ -f "$f" ]] || { echo "Missing reads: $s" >&2; exit 1; }
  reads+=("$f")
done
fastqc -o work/fastqc "${reads[@]}"
bowtie2-build reference/GCF_000146045.2_R64_genomic.fna work/index/S288C
for i in "${!samples[@]}"; do
  s=${samples[$i]}
  bowtie2 -x work/index/S288C -U "${reads[$i]}" -S "work/sam/$s.sam" 2>"work/logs/$s.txt"
done
