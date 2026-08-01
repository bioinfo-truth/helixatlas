#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"

panel="results/kmer_sphere_v6_identity_anchor_panel.json"
test -s "$panel"

accessions="$(uv run python -c 'import json; p=json.load(open("results/kmer_sphere_v6_identity_anchor_panel.json")); print(",".join(x["accession"] for x in p["assemblies"]))')"

uv run ncbi-genome-download \
  --section refseq \
  --assembly-accessions "$accessions" \
  --formats fasta \
  --output-folder data/ncbi \
  --parallel 2 \
  --retries 5 \
  bacteria

uv run python -c '
import json
p=json.load(open("results/kmer_sphere_v6_identity_anchor_panel.json"))
for x in p["assemblies"]:
    print("\t".join((x["ftp_path"], x["fasta_path"], x["fasta_sha256"])))
' | while IFS=$'\t' read -r ftp_path fasta_path expected_sha; do
  actual_sha=""
  if test -s "$fasta_path"; then
    actual_sha="$(shasum -a 256 "$fasta_path" | awk '{print $1}')"
  fi
  if test "$actual_sha" != "$expected_sha"; then
    assembly_dir="${ftp_path##*/}"
    test -n "$assembly_dir" || assembly_dir="${ftp_path%/}"
    assembly_dir="${assembly_dir##*/}"
    mkdir -p "${fasta_path%/*}"
    curl --fail --location --silent --show-error --retry 5 --retry-all-errors \
      --output "$fasta_path" \
      "${ftp_path%/}/${assembly_dir}_genomic.fna.gz"
  fi
  gzip -t "$fasta_path"
  actual_sha="$(shasum -a 256 "$fasta_path" | awk '{print $1}')"
  test "$actual_sha" = "$expected_sha"
done

echo "All frozen v6 FASTA files passed SHA256 and gzip validation."
