#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"

panel="results/kmer_sphere_v7_neighborhood_panel.json"
test -s "$panel"

download_one() {
  accession="$1"
  fasta_path="$2"
  expected_sha="$3"
  actual_sha=""
  if test -s "$fasta_path"; then
    actual_sha="$(shasum -a 256 "$fasta_path" | awk '{print $1}')"
  fi
  if test "$actual_sha" = "$expected_sha" && gzip -t "$fasta_path" 2>/dev/null; then
    return
  fi
  target_dir="${fasta_path%/*}"
  mkdir -p "$target_dir"
  work_dir="$(mktemp -d)"
  zip_path="$work_dir/ncbi_dataset.zip"
  curl --fail --location --silent --show-error --retry 5 --retry-all-errors \
    --output "$zip_path" \
    "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/${accession}/download?include_annotation_type=GENOME_FASTA"
  archive_member="$(unzip -Z1 "$zip_path" | awk '/_genomic\.fna$/ {print; exit}')"
  test -n "$archive_member"
  unzip -p "$zip_path" "$archive_member" | gzip -n > "$fasta_path"
  rm -r "$work_dir"
  gzip -t "$fasta_path"
  actual_sha="$(shasum -a 256 "$fasta_path" | awk '{print $1}')"
  test "$actual_sha" = "$expected_sha"
  echo "$accession"
}
export -f download_one

uv run python -c '
import json
p=json.load(open("results/kmer_sphere_v7_neighborhood_panel.json"))
for x in p["assemblies"]:
    print("{}\t{}\t{}".format(x["accession"], x["fasta_path"], x["fasta_sha256"]))
' | xargs -P 4 -n 3 bash -c 'download_one "$1" "$2" "$3"' _

echo "All 292 frozen v7 FASTA files passed SHA256 and gzip validation."
