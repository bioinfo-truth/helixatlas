#!/usr/bin/env python3
"""Recover three adaptive HDE06 draft assemblies from complete public reads."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

from kmer_sphere_v13a2_data_recovery import (
    ROOT,
    V7,
    V13_RAW,
    classify_distances,
    load_sequences,
    read_gzip_json,
    read_json,
    sha256_path,
    write_json,
)
from kmer_sphere_v6_identity_audit import genome_sketch, sketch_distance


RESULTS = ROOT / "results"
DATA = ROOT / "data/v13a5"
READS = DATA / "reads"
ASSEMBLIES = DATA / "assemblies"
V13A2_CONTRACT = RESULTS / "kmer_sphere_v13a2_recovery_contract.json"
V13A4_CONTRACT = RESULTS / "kmer_sphere_v13a4_screen_contract.json"
V13A4_RESULT = RESULTS / "kmer_sphere_v13a4_whole_genome_screen.json"
PREREG = ROOT / "docs/kmer-sphere-v13a5-de-novo-recovery-preregistration.md"
PANEL = RESULTS / "kmer_sphere_v13a5_panel.json"
DOWNLOAD = RESULTS / "kmer_sphere_v13a5_download.json"
RESULT = RESULTS / "kmer_sphere_v13a5_de_novo_recovery.json"
SELECTED = 3
MIN_SCAFFOLD = 500
MIN_GENOME = 3_000_000
MAX_GENOME = 5_000_000
MAX_SCAFFOLDS = 500
MIN_N50 = 20_000


def freeze_panel() -> dict:
    screen = read_json(V13A4_RESULT)
    run_metadata = {row["run_accession"]: row
                    for row in read_gzip_json(V13_RAW)["rows"]}
    v7 = read_json(V7)
    hde06 = set(v7["neighborhoods"]["HDE06"]["members"])
    candidates = [row for row in screen["runs"]
                  if row["screen_eligible"] and row["global_best_accession"] in hde06]
    candidates.sort(key=lambda row: (-row["best_hde06_sketch_coverage"],
                                     -row["hde06_margin"], row["run_accession"]))
    selected = candidates[:SELECTED]
    if [row["run_accession"] for row in selected] != [
        "SRR26987571", "SRR26987561", "SRR26987551"
    ]:
        raise RuntimeError("adaptive top-three selection changed")
    return {
        "schema_version": 1,
        "experiment": "kmer_sphere_v13a5_adaptive_de_novo_hde06_recovery",
        "status": "frozen_before_full_fastq_download_or_de_novo_assembly",
        "frozen_at_utc": datetime.now(timezone.utc).isoformat(),
        "preregistration": str(PREREG.relative_to(ROOT)),
        "source_artifacts": {str(path.relative_to(ROOT)): sha256_path(path) for path in
                             (V7, V13A2_CONTRACT, V13A4_CONTRACT, V13A4_RESULT)},
        "selection": {
            "adaptive_exploratory": True, "count": SELECTED,
            "order": ["best_hde06_sketch_coverage_desc", "hde06_margin_desc",
                      "run_accession_asc"],
        },
        "assembly": {
            "software": "SPAdes", "mode": "isolate_only_assembler",
            "kmer_sizes": [21, 33, 55, 77], "minimum_scaffold_bp": MIN_SCAFFOLD,
            "minimum_retained_bp": MIN_GENOME, "maximum_retained_bp": MAX_GENOME,
            "maximum_retained_scaffolds": MAX_SCAFFOLDS, "minimum_n50": MIN_N50,
        },
        "classification": read_json(V13A2_CONTRACT)["classification"],
        "units": [{
            "run_accession": row["run_accession"],
            "run_biosample": row["sample_accession"],
            "study_accession": row["study_accession"], "strain": row["strain"],
            "ena_read_count": int(run_metadata[row["run_accession"]]["read_count"]),
            "screen_best_hde06_accession": row["best_hde06_accession"],
            "screen_best_hde06_sketch_coverage": row["best_hde06_sketch_coverage"],
            "screen_hde06_margin": row["hde06_margin"],
            "files": [{"name": Path(url).name, "url": "https://" + url,
                       "bytes": size, "md5": md5}
                      for url, size, md5 in zip(row["fastq_ftp"], row["fastq_bytes"],
                                                row["fastq_md5"], strict=True)],
        } for row in selected],
        "decision": {
            "all_three_must_pass": True,
            "v13b_still_requires_independent_hde06_study": True,
            "replacement_after_failure": False,
        },
    }


def _md5(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _download_file(specification: dict) -> dict:
    READS.mkdir(parents=True, exist_ok=True)
    path = READS / specification["name"]
    if not (path.exists() and path.stat().st_size == specification["bytes"]
            and _md5(path) == specification["md5"]):
        command = ["aria2c", "--continue=true", "--max-connection-per-server=8",
                   "--split=8", "--min-split-size=1M", "--file-allocation=none",
                   "--console-log-level=warn", "--summary-interval=0",
                   "--show-console-readout=false", f"--dir={READS}",
                   f"--out={specification['name']}", specification["url"]]
        subprocess.run(command, check=True)
    observed = {"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size,
                "md5": _md5(path)}
    observed["pass"] = (observed["bytes"] == specification["bytes"]
                        and observed["md5"] == specification["md5"])
    return observed


def download(panel: dict) -> dict:
    specifications = [(unit["run_accession"], mate, file)
                      for unit in panel["units"]
                      for mate, file in enumerate(unit["files"], 1)]
    with ThreadPoolExecutor(max_workers=2) as executor:
        observed = list(executor.map(lambda item: _download_file(item[2]), specifications))
    rows = []
    for (run, mate, specification), result in zip(specifications, observed, strict=True):
        rows.append({"run_accession": run, "mate": mate, "expected": specification,
                     "observed": result})
    return {"schema_version": 1, "panel_sha256": sha256_path(PANEL), "files": rows,
            "all_files_pass": all(row["observed"]["pass"] for row in rows)}


def assemble(panel: dict, spades: Path) -> None:
    version = subprocess.run([str(spades), "--version"], check=True,
                             capture_output=True, text=True).stdout.strip()
    print(version, flush=True)
    ASSEMBLIES.mkdir(parents=True, exist_ok=True)
    for unit in panel["units"]:
        run = unit["run_accession"]
        output = ASSEMBLIES / run
        scaffolds = output / "scaffolds.fasta"
        if scaffolds.exists():
            print(f"assembly exists: {run}", flush=True); continue
        command = [str(spades), "--isolate", "--only-assembler", "-k", "21,33,55,77",
                   "-1", str(READS / unit["files"][0]["name"]),
                   "-2", str(READS / unit["files"][1]["name"]),
                   "-t", "4", "-m", "12", "-o", str(output)]
        subprocess.run(command, check=True)
        print(f"assembled: {run}", flush=True)


def _filtered_scaffolds(path: Path) -> tuple[list[str], list[int], str]:
    identifiers, sequences = load_fasta_records(path)
    retained = [(identifier, sequence) for identifier, sequence in zip(identifiers, sequences)
                if len(sequence) >= MIN_SCAFFOLD]
    output = path.with_name("scaffolds.min500.fasta.gz")
    with output.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            for identifier, sequence in retained:
                handle.write(f">{identifier}\n".encode())
                for start in range(0, len(sequence), 80):
                    handle.write((sequence[start:start + 80] + "\n").encode())
    lengths = [len(sequence) for _, sequence in retained]
    return [sequence for _, sequence in retained], lengths, str(output.relative_to(ROOT))


def load_fasta_records(path: Path) -> tuple[list[str], list[str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    records: list[tuple[str, str]] = []
    identifier: str | None = None
    sequence: list[str] = []
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if identifier is not None:
                    records.append((identifier, "".join(sequence).upper()))
                identifier = line[1:].split()[0]
                sequence = []
            else:
                if identifier is None:
                    raise ValueError(f"sequence before FASTA header in {path}")
                sequence.append(line)
    if identifier is not None:
        records.append((identifier, "".join(sequence).upper()))
    if not records:
        raise ValueError(f"no FASTA records in {path}")
    records.sort(key=lambda record: (-len(record[1]), record[0]))
    return [record[0] for record in records], [record[1] for record in records]


def _n50(lengths: list[int]) -> int:
    threshold = sum(lengths) / 2
    cumulative = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= threshold:
            return length
    return 0


def _fastq_record(handle):
    header = handle.readline()
    if not header:
        return None
    sequence = handle.readline().strip()
    plus = handle.readline()
    quality = handle.readline().strip()
    if not plus or not quality or not header.startswith("@") or not plus.startswith("+"):
        raise ValueError("malformed FASTQ")
    if len(sequence) != len(quality):
        raise ValueError("FASTQ sequence/quality length mismatch")
    identifier = header[1:].split()[0].removesuffix("/1").removesuffix("/2")
    return identifier


def pair_integrity(left: Path, right: Path) -> dict:
    pairs = discordant = 0
    with gzip.open(left, "rt") as one, gzip.open(right, "rt") as two:
        while True:
            left_id = _fastq_record(one); right_id = _fastq_record(two)
            if left_id is None or right_id is None:
                if left_id is not None or right_id is not None:
                    raise ValueError("mate FASTQ counts differ")
                break
            discordant += int(left_id != right_id)
            pairs += 1
    return {"parsed_pairs": pairs, "discordant_pair_ids": discordant}


def audit(panel: dict, download_result: dict, spades: Path) -> dict:
    v7 = read_json(V7)
    target_sequences = {
        label: load_sequences(ROOT / next(row["fasta_path"] for row in v7["assemblies"]
                                          if row["accession"] == accession))
        for label, accession in panel["classification"]["targets"].items()
    }
    target_sketch = {label: genome_sketch(sequences)
                     for label, sequences in target_sequences.items()}
    units = []
    download_by_run = {}
    for file in download_result["files"]:
        download_by_run.setdefault(file["run_accession"], []).append(file)
    for unit in panel["units"]:
        run = unit["run_accession"]
        integrity = pair_integrity(READS / unit["files"][0]["name"],
                                   READS / unit["files"][1]["name"])
        scaffolds = ASSEMBLIES / run / "scaffolds.fasta"
        sequences, lengths, filtered_path = _filtered_scaffolds(scaffolds)
        sketch = genome_sketch(sequences)
        d04 = sketch_distance(target_sketch["HDE04"], sketch)
        d06 = sketch_distance(target_sketch["HDE06"], sketch)
        classification = classify_distances(d04, d06, panel["classification"])
        metrics = {"retained_scaffolds": len(lengths), "retained_bp": sum(lengths),
                   "n50": _n50(lengths), "hde04_sketch_distance": d04,
                   "hde06_sketch_distance": d06, "classification": classification,
                   "filtered_fasta": filtered_path,
                   "filtered_fasta_sha256": sha256_path(ROOT / filtered_path)}
        gates = {
            "fastq_bytes_and_md5_exact": all(
                row["observed"]["pass"] for row in download_by_run[run]
            ),
            "ena_pair_count_exact": integrity["parsed_pairs"] == unit["ena_read_count"],
            "pair_ids_exact": integrity["discordant_pair_ids"] == 0,
            "genome_size_3_to_5_mb": MIN_GENOME <= sum(lengths) <= MAX_GENOME,
            "scaffolds_at_most_500": len(lengths) <= MAX_SCAFFOLDS,
            "n50_at_least_20kb": _n50(lengths) >= MIN_N50,
            "classified_hde06": classification == "HDE06",
        }
        units.append({**unit, "fastq_integrity": integrity,
                      "assembly_metrics": metrics, "gates": gates,
                      "all_pass": all(gates.values())})
    recovered = all(row["all_pass"] for row in units) and download_result["all_files_pass"]
    version = subprocess.run([str(spades), "--version"], check=True,
                             capture_output=True, text=True).stdout.strip()
    return {
        "schema_version": 1, "experiment": panel["experiment"], "status": "complete",
        "panel_sha256": sha256_path(PANEL), "download_sha256": sha256_path(DOWNLOAD),
        "spades_version": version, "units": units,
        "new_hde06_units_recovered": sum(row["all_pass"] for row in units),
        "hde06_studies": sorted({row["study_accession"] for row in units if row["all_pass"]}),
        "all_three_units_recovered": recovered,
        "v13b_hde06_unit_count_gate_after_recovery": recovered,
        "v13b_hde06_study_gate_after_recovery": False,
        "minimum_additional_hde06_units": 1 if recovered else 3 - sum(row["all_pass"] for row in units),
        "additional_unit_must_be_independent_study": True,
        "advance_to_v13b": False, "advance_to_terminal_strain_claim": False,
        "advance_to_open_world_claim": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-panel", action="store_true")
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--assemble", action="store_true")
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--spades", type=Path)
    args = parser.parse_args()
    if args.freeze_panel:
        if not PANEL.exists():
            write_json(PANEL, freeze_panel())
        print(json.dumps({"panel": str(PANEL.relative_to(ROOT)),
                          "runs": [row["run_accession"] for row in read_json(PANEL)["units"]]}))
    elif args.download:
        write_json(DOWNLOAD, download(read_json(PANEL)))
        print(json.dumps({"files": len(read_json(DOWNLOAD)["files"]),
                          "all_pass": read_json(DOWNLOAD)["all_files_pass"]}))
    elif args.assemble:
        if not args.spades:
            raise SystemExit("--spades is required")
        assemble(read_json(PANEL), args.spades)
    elif args.audit:
        if not args.spades:
            raise SystemExit("--spades is required")
        write_json(RESULT, audit(read_json(PANEL), read_json(DOWNLOAD), args.spades))
        payload = read_json(RESULT)
        print(json.dumps({"recovered": payload["new_hde06_units_recovered"],
                          "studies": payload["hde06_studies"],
                          "advance_to_v13b": payload["advance_to_v13b"]}))
    else:
        parser.error("choose an action")


if __name__ == "__main__":
    main()
