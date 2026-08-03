#!/usr/bin/env bash
set -euo pipefail

mkdir -p data/v12a3/reads data/v12a3/genomes

download_fastq() {
  local output="$1"
  local url="$2"
  if command -v aria2c >/dev/null 2>&1; then
    aria2c --continue=true --max-connection-per-server=16 --split=16 \
      --min-split-size=1M --file-allocation=none --console-log-level=warn \
      --summary-interval=0 --show-console-readout=false \
      --dir="$(dirname "$output")" \
      --out="$(basename "$output")" "$url"
  else
    curl --fail --location --continue-at - --silent --show-error \
      --output "$output" "$url"
  fi
}

download_fastq data/v12a3/reads/SRR9729124_1.fastq.gz \
  https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR972/004/SRR9729124/SRR9729124_1.fastq.gz &
download_fastq data/v12a3/reads/SRR9729124_2.fastq.gz \
  https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR972/004/SRR9729124/SRR9729124_2.fastq.gz &
download_fastq data/v12a3/reads/SRR9729120_1.fastq.gz \
  https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR972/000/SRR9729120/SRR9729120_1.fastq.gz &
download_fastq data/v12a3/reads/SRR9729120_2.fastq.gz \
  https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR972/000/SRR9729120/SRR9729120_2.fastq.gz &
download_fastq data/v12a3/reads/SRR22121293_1.fastq.gz \
  https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR221/093/SRR22121293/SRR22121293_1.fastq.gz &
download_fastq data/v12a3/reads/SRR22121293_2.fastq.gz \
  https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR221/093/SRR22121293/SRR22121293_2.fastq.gz &
wait

assemblies=(
  GCF_016803185.1 GCF_016803255.1 GCF_019127575.1
  GCF_019249655.2 GCF_051861805.1 GCF_026015505.1
)
missing=()
for accession in "${assemblies[@]}"; do
  if ! find data/v12a3/genomes data/ncbi -type f \
      -name "${accession}*_genomic.fna.gz" -print -quit 2>/dev/null | grep -q .; then
    missing+=("$accession")
  fi
done
if ((${#missing[@]})); then
  accessions=$(IFS=,; printf '%s' "${missing[*]}")
  uv run ncbi-genome-download bacteria \
    --section refseq \
    --formats fasta \
    --assembly-accessions "$accessions" \
    --output-folder data/v12a3/genomes \
    --flat-output \
    --parallel 2 \
    --retries 2
fi
