#!/usr/bin/env python3
"""Screen unresolved public runs against all frozen V7 genome sketches."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from kmer_sphere_v6_identity_audit import (
    _mix_codes,
    canonical_codes,
    genome_sketch,
    load_fasta,
)
from kmer_sphere_v13a2_data_recovery import (
    ROOT,
    V7,
    V13_RAW,
    read_gzip_json,
    read_json,
    sha256_path,
    write_json,
)


RESULTS = ROOT / "results"
V13A3_CONTRACT = RESULTS / "kmer_sphere_v13a3_alias_contract.json"
V13A3_RESULT = RESULTS / "kmer_sphere_v13a3_alias_recovery.json"
PREREG = ROOT / "docs/kmer-sphere-v13a4-whole-genome-screen-preregistration.md"
CONTRACT = RESULTS / "kmer_sphere_v13a4_screen_contract.json"
CHECKPOINT = RESULTS / "kmer_sphere_v13a4_screen_checkpoint.json"
RESULT = RESULTS / "kmer_sphere_v13a4_whole_genome_screen.json"
SAMPLE_PAIRS = 50_000
MIN_SAMPLE_PAIRS = 49_000
MIN_SKETCH_COVERAGE = 0.50
MIN_LABEL_MARGIN = 0.02
REFERENCE_CACHE = Path("/tmp/helixatlas_v13a4_reference_sketches.npz")


def build_contract() -> dict:
    alias_contract = read_json(V13A3_CONTRACT)
    run_map = {row["run_accession"]: row for row in read_gzip_json(V13_RAW)["rows"]}
    runs = []
    for accession in alias_contract["run_universe"]["run_accessions"]:
        row = run_map[accession]
        runs.append({
            "run_accession": accession, "sample_accession": row["sample_accession"],
            "study_accession": row["study_accession"], "strain": row.get("strain"),
            "fastq_ftp": row["fastq_ftp"], "fastq_bytes": row["fastq_bytes"],
            "fastq_md5": row["fastq_md5"],
        })
    v7 = read_json(V7)
    return {
        "schema_version": 1,
        "experiment": "kmer_sphere_v13a4_independent_whole_genome_read_screen",
        "status": "frozen_before_unresolved_read_sequence_streaming",
        "frozen_at_utc": datetime.now(timezone.utc).isoformat(),
        "preregistration": str(PREREG.relative_to(ROOT)),
        "source_artifacts": {str(path.relative_to(ROOT)): sha256_path(path) for path in
                             (V7, V13_RAW, V13A3_CONTRACT, V13A3_RESULT)},
        "references": {
            "count": len(v7["assemblies"]), "canonical_kmer": 21,
            "bottom_sketch_size": 4096,
            "hde06_members": v7["neighborhoods"]["HDE06"]["members"],
            "caller_features_used": False,
        },
        "screen": {
            "first_synchronized_pairs": SAMPLE_PAIRS,
            "minimum_pairs": MIN_SAMPLE_PAIRS,
            "minimum_best_hde06_sketch_coverage": MIN_SKETCH_COVERAGE,
            "minimum_margin_over_best_non_hde06": MIN_LABEL_MARGIN,
            "global_best_must_be_hde06": True,
        },
        "runs": runs,
        "bulk_identity_audit_gate": {"screen_positive_units": 3, "studies": 2},
    }


def _parts(value: str) -> list[str]:
    return [part for part in str(value or "").split(";") if part]


def _record(handle: io.TextIOBase):
    header = handle.readline()
    if not header:
        return None
    sequence = handle.readline().strip().upper()
    plus = handle.readline()
    quality = handle.readline().strip()
    if not plus or not quality or not header.startswith("@") or not plus.startswith("+"):
        raise ValueError("malformed FASTQ")
    if len(sequence) != len(quality):
        raise ValueError("sequence/quality length mismatch")
    identifier = header[1:].split()[0].removesuffix("/1").removesuffix("/2")
    return identifier, sequence


def _open_fastq(url: str):
    request = urllib.request.Request(
        "https://" + url.removeprefix("https://").removeprefix("ftp://"),
        headers={"User-Agent": "HelixAtlas-V13a4/1.0",
                 "Range": "bytes=0-67108863"},
    )
    response = urllib.request.urlopen(request, timeout=180)
    gzip_handle = gzip.GzipFile(fileobj=response)
    text_handle = io.TextIOWrapper(gzip_handle)
    return response, gzip_handle, text_handle


def sample_run(run: dict) -> tuple[np.ndarray, dict]:
    urls, sizes, md5s = (_parts(run[field]) for field in
                         ("fastq_ftp", "fastq_bytes", "fastq_md5"))
    if not (len(urls) == len(sizes) == len(md5s) == 2):
        raise ValueError("FASTQ tuple is not paired")
    opened = [_open_fastq(url) for url in urls]
    sequences = []
    digest = hashlib.sha256()
    discordant = 0
    first_id = last_id = None
    try:
        for _ in range(SAMPLE_PAIRS):
            left = _record(opened[0][2]); right = _record(opened[1][2])
            if left is None or right is None:
                if left is not None or right is not None:
                    raise ValueError("mate files ended at different sampled positions")
                break
            if left[0] != right[0]:
                discordant += 1
            first_id = first_id or left[0]; last_id = left[0]
            for identifier, sequence in (left, right):
                digest.update(identifier.encode()); digest.update(b"\0")
                digest.update(sequence.encode()); digest.update(b"\n")
                sequences.append(sequence)
    finally:
        for response, gzip_handle, text_handle in opened:
            text_handle.close(); gzip_handle.close(); response.close()
    joined = ("N" * 21).join(sequences)
    hashes = np.unique(_mix_codes(canonical_codes(joined, 21)))
    return hashes, {
        "sampled_pairs": len(sequences) // 2, "discordant_pair_ids": discordant,
        "first_pair_id": first_id, "last_pair_id": last_id,
        "sample_sha256": digest.hexdigest(), "unique_hashed_21mers": len(hashes),
        "fastq_ftp": urls, "fastq_bytes": [int(value) for value in sizes],
        "fastq_md5": md5s,
    }


def reference_sketches() -> tuple[list[str], np.ndarray, set[str]]:
    v7 = read_json(V7)
    v7_sha = sha256_path(V7)
    if REFERENCE_CACHE.exists():
        cached = np.load(REFERENCE_CACHE, allow_pickle=False)
        if str(cached["v7_sha"]) == v7_sha:
            return (cached["accessions"].tolist(), cached["sketches"],
                    set(v7["neighborhoods"]["HDE06"]["members"]))
    accessions, sketches = [], []
    for index, row in enumerate(v7["assemblies"], 1):
        identifiers, sequences = load_fasta(ROOT / row["fasta_path"])
        sketch = genome_sketch(sequences)
        if len(sketch) != 4096:
            raise RuntimeError(f"short reference sketch: {row['accession']}")
        accessions.append(row["accession"]); sketches.append(sketch)
        if index % 50 == 0:
            print(f"reference {index}/{len(v7['assemblies'])}", flush=True)
    matrix = np.stack(sketches)
    np.savez_compressed(REFERENCE_CACHE, v7_sha=np.asarray(v7_sha),
                        accessions=np.asarray(accessions), sketches=matrix)
    return accessions, matrix, set(v7["neighborhoods"]["HDE06"]["members"])


def score(read_hashes: np.ndarray, accessions: list[str], sketches: np.ndarray,
          hde06: set[str]) -> dict:
    flat = sketches.ravel()
    indexes = np.searchsorted(read_hashes, flat)
    valid = indexes < len(read_hashes)
    hits = np.zeros(len(flat), dtype=bool)
    hits[valid] = read_hashes[indexes[valid]] == flat[valid]
    coverages = hits.reshape(sketches.shape).mean(axis=1)
    order = np.argsort(-coverages, kind="stable")
    hde_indexes = [index for index, accession in enumerate(accessions) if accession in hde06]
    other_indexes = [index for index, accession in enumerate(accessions) if accession not in hde06]
    best_hde = max(hde_indexes, key=lambda index: (coverages[index], accessions[index]))
    best_other = max(other_indexes, key=lambda index: (coverages[index], accessions[index]))
    best = int(order[0])
    margin = float(coverages[best_hde] - coverages[best_other])
    return {
        "global_best_accession": accessions[best],
        "global_best_sketch_coverage": float(coverages[best]),
        "best_hde06_accession": accessions[best_hde],
        "best_hde06_sketch_coverage": float(coverages[best_hde]),
        "best_non_hde06_accession": accessions[best_other],
        "best_non_hde06_sketch_coverage": float(coverages[best_other]),
        "hde06_margin": margin,
        "top_five": [{"accession": accessions[int(index)],
                      "sketch_coverage": float(coverages[int(index)])}
                     for index in order[:5]],
        "screen_positive": bool(accessions[best] in hde06
                                and coverages[best_hde] >= MIN_SKETCH_COVERAGE
                                and margin >= MIN_LABEL_MARGIN),
    }


def run_screen(contract: dict) -> dict:
    accessions, sketches, hde06 = reference_sketches()
    completed = {}
    if CHECKPOINT.exists():
        checkpoint = read_json(CHECKPOINT)
        if checkpoint.get("contract_sha256") == sha256_path(CONTRACT):
            completed = {row["run_accession"]: row for row in checkpoint["runs"]
                         if "error" not in row}
    pending = [run for run in contract["runs"]
               if run["run_accession"] not in completed]

    def process(run: dict) -> dict:
        try:
            hashes, sampling = sample_run(run)
            scoring = score(hashes, accessions, sketches, hde06)
            result = {**run, **sampling, **scoring,
                      "screen_eligible": (sampling["sampled_pairs"] >= MIN_SAMPLE_PAIRS
                                          and sampling["discordant_pair_ids"] == 0)}
            if not result["screen_eligible"]:
                result["screen_positive"] = False
            return result
        except Exception as error:
            return {**run, "screen_eligible": False, "screen_positive": False,
                    "error": f"{type(error).__name__}: {error}"}

    # ENA throttles concurrent paired streams from one client. Run directly in
    # the main thread; a worker-thread wrapper also reduced measured throughput.
    for run in pending:
        accession = run["run_accession"]
        row = process(run)
        if not row["screen_eligible"]:
            row["screen_positive"] = False
        completed[accession] = row
        write_json(CHECKPOINT, {"schema_version": 1,
                               "contract_sha256": sha256_path(CONTRACT),
                               "runs": [completed[key] for key in sorted(completed)]})
        print(f"screen {len(completed)}/{len(contract['runs'])}: {accession} "
              f"positive={row['screen_positive']}", flush=True)
    rows = [completed[key] for key in sorted(completed)]
    positives = [row for row in rows if row["screen_positive"]]
    studies = sorted({row["study_accession"] for row in positives})
    gates = {
        "all_runs_screened": len(rows) == len(contract["runs"]),
        "all_runs_screen_eligible": all(row["screen_eligible"] for row in rows),
        "screen_positive_units_at_least_3": len(positives) >= 3,
        "screen_positive_studies_at_least_2": len(studies) >= 2,
    }
    return {
        "schema_version": 1, "experiment": contract["experiment"], "status": "complete",
        "contract_sha256": sha256_path(CONTRACT), "runs": rows,
        "screen_positive_runs": positives, "screen_positive_studies": studies,
        "counts": {"runs": len(rows), "eligible": sum(row["screen_eligible"] for row in rows),
                   "positive": len(positives), "errors": sum("error" in row for row in rows)},
        "gates": gates,
        "bulk_fastq_identity_audit_authorized": all(gates.values()),
        "advance_to_v13b": False,
        "advance_to_terminal_strain_claim": False,
        "advance_to_open_world_claim": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-contract", action="store_true")
    parser.add_argument("--screen", action="store_true")
    args = parser.parse_args()
    if args.freeze_contract:
        if not CONTRACT.exists():
            write_json(CONTRACT, build_contract())
        payload = read_json(CONTRACT)
        print(json.dumps({"contract": str(CONTRACT.relative_to(ROOT)),
                          "runs": len(payload["runs"])}))
    elif args.screen:
        write_json(RESULT, run_screen(read_json(CONTRACT)))
        payload = read_json(RESULT)
        print(json.dumps({"counts": payload["counts"],
                          "bulk_fastq_identity_audit_authorized":
                          payload["bulk_fastq_identity_audit_authorized"]}))
    else:
        parser.error("choose --freeze-contract or --screen")


if __name__ == "__main__":
    main()
