#!/usr/bin/env bash
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"

first="data/ncbi/refseq/bacteria/GCF_019249655.2/GCF_019249655.2_ASM1924965v2_genomic.fna.gz"
second="data/ncbi/refseq/bacteria/GCF_019249805.2/GCF_019249805.2_P4E_genomic.fna.gz"

if test -s "$first" && test -s "$second"; then
  echo "Whole-genome panel is already present under data/ncbi."
  exit 0
fi

uv run ncbi-genome-download \
  --assembly-accessions GCF_019249655.2,GCF_019249805.2 \
  --formats fasta \
  --output-folder data/ncbi \
  --parallel 2 \
  bacteria

test -s "$first"
test -s "$second"

echo "Whole-genome panel is available under data/ncbi."
