#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"

panel="results/kmer_sphere_v6b_identity_scope_panel.json"
test -s "$panel"

download_one() {
  accession="$1"
  fasta_path="$2"
  if test -s "$fasta_path" && gzip -t "$fasta_path" 2>/dev/null; then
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
  gzip -t "$fasta_path"
  rm -r "$work_dir"
  echo "$accession"
}
export -f download_one

uv run python -c '
import json
p=json.load(open("results/kmer_sphere_v6b_identity_scope_panel.json"))
for x in p["assemblies"]:
    print("{}\t{}".format(x["accession"], x["fasta_path"]))
' | xargs -P 4 -n 2 bash -c 'download_one "$1" "$2"' _

uv run python -c '
import gzip, json
p=json.load(open("results/kmer_sphere_v6b_identity_scope_panel.json"))
for x in p["assemblies"]:
    with gzip.open(x["fasta_path"], "rb") as h:
        while h.read(1024 * 1024):
            pass
print("Validated {} v6b catalog-delta FASTA files.".format(len(p["assemblies"])))
'
