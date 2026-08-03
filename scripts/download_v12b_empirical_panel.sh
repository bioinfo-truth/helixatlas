#!/usr/bin/env bash
set -euo pipefail

destination="data/v12b/source_reads"
mkdir -p "$destination"

download_and_verify() {
  local name="$1"
  local url="$2"
  local expected_bytes="$3"
  local expected_md5="$4"
  local output="$destination/$name"
  local observed_md5=""

  if [[ -f "$output" ]] && [[ "$(stat -f %z "$output")" == "$expected_bytes" ]]; then
    observed_md5="$(md5 -q "$output")"
  fi
  if [[ "$observed_md5" != "$expected_md5" ]]; then
    if command -v aria2c >/dev/null 2>&1; then
      aria2c --continue=true --allow-overwrite=true --auto-file-renaming=false \
        --max-connection-per-server=8 --split=8 --min-split-size=1M \
        --dir="$destination" --out="$name" "$url"
    else
      curl --fail --location --retry 5 --retry-delay 2 --continue-at - \
        --output "$output" "$url"
    fi
  fi
  if [[ "$(stat -f %z "$output")" != "$expected_bytes" ]]; then
    echo "byte-count verification failed for $name" >&2
    return 1
  fi
  if [[ "$(md5 -q "$output")" != "$expected_md5" ]]; then
    echo "MD5 verification failed for $name" >&2
    return 1
  fi
  echo "verified $name"
}

download_and_verify \
  "SRR22121255_1.fastq.gz" \
  "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR221/055/SRR22121255/SRR22121255_1.fastq.gz" \
  "86255083" "39b46ffbfd557c1a1faa87554d8296c4" &
pids=("$!")
download_and_verify \
  "SRR22121255_2.fastq.gz" \
  "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR221/055/SRR22121255/SRR22121255_2.fastq.gz" \
  "95030857" "8068cc665b838f2895a30661ed61a975" &
pids+=("$!")
download_and_verify \
  "SRR31382218_1.fastq.gz" \
  "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR313/018/SRR31382218/SRR31382218_1.fastq.gz" \
  "205526752" "7c7a6db0dfd745663b3c28684ccde167" &
pids+=("$!")
download_and_verify \
  "SRR31382218_2.fastq.gz" \
  "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR313/018/SRR31382218/SRR31382218_2.fastq.gz" \
  "221239539" "26f0e82971f2f4df9ace1f3e032af8c3" &
pids+=("$!")
download_and_verify \
  "SRR15171190_1.fastq.gz" \
  "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR151/090/SRR15171190/SRR15171190_1.fastq.gz" \
  "269519257" "f2aceb944aa55030e1a8010e5ab8dc95" &
pids+=("$!")
download_and_verify \
  "SRR15171190_2.fastq.gz" \
  "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR151/090/SRR15171190/SRR15171190_2.fastq.gz" \
  "290916187" "5c3bc7f9e412bf3d7caeeb8e5c051b15" &
pids+=("$!")

status=0
for pid in "${pids[@]}"; do
  wait "$pid" || status=1
done
exit "$status"
