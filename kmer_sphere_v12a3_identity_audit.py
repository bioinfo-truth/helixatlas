#!/usr/bin/env python3
"""Adjudicate HDE06 strain-alias reads against frozen assemblies."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from Bio import SeqIO

from kmer_sphere_v6_identity_audit import (
    canonical_codes,
    canonical_codes_with_positions,
)


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data/v12a3"
RESULTS = ROOT / "results"
V7 = RESULTS / "kmer_sphere_v7_neighborhood_panel.json"
V12A2 = RESULTS / "kmer_sphere_v12a2_recovery.json"
PREREG = ROOT / "docs/kmer-sphere-v12a3-preregistration.md"
PANEL = RESULTS / "kmer_sphere_v12a3_panel.json"
RESULT = RESULTS / "kmer_sphere_v12a3_identity.json"

KMER = 21
SAMPLE_PAIRS = 50_000
ASSEMBLY_BINS = 100
MARKERS_PER_BIN = 50
MIN_SAMPLE_PAIRS = 49_000
MIN_TARGET_MATCH = 0.80
MIN_NEXT_MARGIN = 0.02
MIN_BIN_BREADTH = 0.95

ASSEMBLIES = [
    "GCF_016803185.1", "GCF_016803255.1", "GCF_019127575.1",
    "GCF_019249655.2", "GCF_051861805.1", "GCF_026015505.1",
]

RUNS = [
    {
        "run_accession": "SRR9729124",
        "provenance": "strain_alias",
        "run_biosample": "SAMN12328921",
        "assembly_biosample": "SAMN12329126",
        "strain": "Y7FG",
        "target_assembly": "GCF_016803185.1",
        "ena_read_count": 11_590_873,
        "files": [
            {"name": "SRR9729124_1.fastq.gz", "size": 935_523_175,
             "md5": "7d2cd24ef81cc8d3df1337af9338d58a"},
            {"name": "SRR9729124_2.fastq.gz", "size": 1_175_961_910,
             "md5": "decc3e5591be1ed3788150a578eebcec"},
        ],
    },
    {
        "run_accession": "SRR9729120",
        "provenance": "strain_alias",
        "run_biosample": "SAMN12328920",
        "assembly_biosample": "SAMN12329125",
        "strain": "Y7XP",
        "target_assembly": "GCF_016803255.1",
        "ena_read_count": 11_973_188,
        "files": [
            {"name": "SRR9729120_1.fastq.gz", "size": 954_591_470,
             "md5": "5c592fde673b4508a8558e96d201e4ea"},
            {"name": "SRR9729120_2.fastq.gz", "size": 1_170_404_782,
             "md5": "120dbf1e73339c15775ad41aefb4c5a4"},
        ],
    },
    {
        "run_accession": "SRR22121293",
        "provenance": "exact_biosample_outside_both",
        "run_biosample": "SAMN31497810",
        "assembly_biosample": "SAMN31497810",
        "strain": "Ind63-37",
        "target_assembly": "GCF_026015505.1",
        "ena_read_count": 717_294,
        "files": [
            {"name": "SRR22121293_1.fastq.gz", "size": 80_667_885,
             "md5": "9fc96baa523b7d358d915f7671fc19b0"},
            {"name": "SRR22121293_2.fastq.gz", "size": 96_582_849,
             "md5": "b901f60d73e400e2a96e2d3cc64e3ed9"},
        ],
    },
]


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def write_json(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def sha256_path(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def md5_path(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def find_assembly_path(accession: str) -> Path:
    matches = sorted((DATA / "genomes").glob(f"{accession}*_genomic.fna.gz"))
    if not matches:
        matches = sorted((ROOT / "data/ncbi").glob(
            f"**/{accession}*_genomic.fna.gz"
        ))
    if len(matches) != 1:
        raise FileNotFoundError(f"expected one FASTA for {accession}, found {matches}")
    return matches[0]


def load_fasta(path: Path) -> list[str]:
    with gzip.open(path, "rt") as handle:
        return [str(record.seq).upper() for record in SeqIO.parse(handle, "fasta")]


def freeze_panel() -> dict:
    v7 = read_json(V7)
    assembly_map = {row["accession"]: row for row in v7["assemblies"]}
    return {
        "schema_version": 1,
        "experiment": "kmer_sphere_v12a3_strain_alias_identity_adjudication",
        "status": "frozen_before_sequence_download_or_inspection",
        "frozen_on": "2026-08-03",
        "preregistration": str(PREREG.relative_to(ROOT)),
        "source_artifacts": {
            str(V7.relative_to(ROOT)): sha256_path(V7),
            str(V12A2.relative_to(ROOT)): sha256_path(V12A2),
        },
        "parameters": {
            "canonical_kmer": KMER,
            "sample_pairs": SAMPLE_PAIRS,
            "assembly_bins": ASSEMBLY_BINS,
            "markers_per_bin": MARKERS_PER_BIN,
            "minimum_sample_pairs": MIN_SAMPLE_PAIRS,
            "minimum_target_match_fraction": MIN_TARGET_MATCH,
            "minimum_next_best_margin": MIN_NEXT_MARGIN,
            "minimum_bin_breadth": MIN_BIN_BREADTH,
        },
        "assemblies": [{
            "accession": accession,
            "biosample": assembly_map[accession]["biosample"],
            "strain": assembly_map[accession]["strain"],
            "genome_size": assembly_map[accession]["genome_size"],
        } for accession in ASSEMBLIES],
        "runs": RUNS,
        "alias_metadata_caveat": (
            "strain/organism/owner agree, but BioSample, collection date and "
            "BioProject differ; sequence identity is required"
        ),
    }


def _fastq_records(handle):
    while True:
        header = handle.readline()
        if not header:
            return
        sequence = handle.readline().strip().upper()
        plus = handle.readline()
        quality = handle.readline().strip()
        if not plus or not quality or not header.startswith("@") or not plus.startswith("+"):
            raise ValueError("malformed FASTQ record")
        if len(sequence) != len(quality):
            raise ValueError("FASTQ sequence/quality length mismatch")
        yield header[1:].split()[0].removesuffix("/1").removesuffix("/2"), sequence


def sample_pairs(r1: Path, r2: Path, expected_spots: int) -> tuple[list[str], dict]:
    # ENA read_count is the number of spots for paired FASTQ rows; each spot
    # contributes one R1/R2 pair.
    expected_pairs = max(1, expected_spots)
    stride = max(1, expected_pairs // SAMPLE_PAIRS)
    sampled = []
    pair_count = 0
    discordant = 0
    with gzip.open(r1, "rt") as left, gzip.open(r2, "rt") as right:
        left_iter = _fastq_records(left)
        right_iter = _fastq_records(right)
        while True:
            one = next(left_iter, None)
            two = next(right_iter, None)
            if one is None or two is None:
                if one is not None or two is not None:
                    raise ValueError("R1/R2 record counts differ")
                break
            if one[0] != two[0]:
                discordant += 1
            if pair_count % stride == 0 and len(sampled) // 2 < SAMPLE_PAIRS:
                sampled.extend((one[1], two[1]))
            pair_count += 1
    return sampled, {
        "total_pairs": pair_count,
        "sampled_pairs": len(sampled) // 2,
        "sampling_stride": stride,
        "discordant_pair_ids": discordant,
    }


def genome_code_array(sequences: list[str]) -> np.ndarray:
    pieces = [canonical_codes(sequence, KMER) for sequence in sequences]
    return np.unique(np.concatenate(pieces))


def containment_fraction(read_codes: np.ndarray, genome_codes: np.ndarray,
                         chunk_size: int = 1_000_000) -> float:
    matched = 0
    for start in range(0, len(read_codes), chunk_size):
        values = read_codes[start:start + chunk_size]
        indices = np.searchsorted(genome_codes, values)
        valid = indices < len(genome_codes)
        if np.any(valid):
            matched += int(np.sum(genome_codes[indices[valid]] == values[valid]))
    return matched / len(read_codes) if len(read_codes) else 0.0


def marker_breadth(sequences: list[str], read_unique: np.ndarray) -> dict:
    lengths = [len(sequence) for sequence in sequences]
    total_length = sum(lengths)
    bins: list[list[np.uint64]] = [[] for _ in range(ASSEMBLY_BINS)]
    offset = 0
    for sequence in sequences:
        codes, positions = canonical_codes_with_positions(sequence, KMER)
        global_positions = positions + offset
        bin_ids = np.minimum(
            ASSEMBLY_BINS - 1,
            (global_positions * ASSEMBLY_BINS // total_length).astype(int),
        )
        for bin_id in range(ASSEMBLY_BINS):
            values = codes[bin_ids == bin_id]
            if not len(values):
                continue
            indices = np.linspace(0, len(values) - 1,
                                  min(MARKERS_PER_BIN, len(values)), dtype=int)
            bins[bin_id].extend(values[indices].tolist())
        offset += len(sequence)
    supported = []
    fractions = []
    for values in bins:
        markers = np.unique(np.asarray(values, dtype=np.uint64))
        if not len(markers):
            supported.append(False)
            fractions.append(0.0)
            continue
        indices = np.searchsorted(read_unique, markers)
        valid = indices < len(read_unique)
        present = int(np.sum(read_unique[indices[valid]] == markers[valid]))
        fraction = present / len(markers)
        fractions.append(fraction)
        supported.append(present > 0)
    return {
        "supported_bins": int(sum(supported)),
        "total_bins": ASSEMBLY_BINS,
        "bin_breadth": sum(supported) / ASSEMBLY_BINS,
        "median_marker_fraction": float(np.median(fractions)),
        "minimum_marker_fraction": float(min(fractions)),
    }


def audit_run(run: dict, assembly_sequences: dict[str, list[str]],
              assembly_codes: dict[str, np.ndarray]) -> dict:
    paths = [DATA / "reads" / file["name"] for file in run["files"]]
    files = []
    for specification, path in zip(run["files"], paths, strict=True):
        files.append({
            "path": str(path.relative_to(ROOT)),
            "expected_size": specification["size"],
            "observed_size": path.stat().st_size,
            "expected_md5": specification["md5"],
            "observed_md5": md5_path(path),
        })
    if not all(row["expected_size"] == row["observed_size"] for row in files):
        raise RuntimeError(f"FASTQ size mismatch for {run['run_accession']}")
    if not all(row["expected_md5"] == row["observed_md5"] for row in files):
        raise RuntimeError(f"FASTQ MD5 mismatch for {run['run_accession']}")
    sampled, pair_metrics = sample_pairs(paths[0], paths[1], run["ena_read_count"])
    joined = ("N" * KMER).join(sampled)
    read_codes = canonical_codes(joined, KMER)
    read_unique = np.unique(read_codes)
    matches = {
        accession: containment_fraction(read_codes, codes)
        for accession, codes in assembly_codes.items()
    }
    ordered = sorted(matches.items(), key=lambda item: (-item[1], item[0]))
    target = run["target_assembly"]
    target_match = matches[target]
    second_best = max(value for accession, value in matches.items()
                      if accession != target)
    breadth = marker_breadth(assembly_sequences[target], read_unique)
    gates = {
        "file_sizes_exact": all(row["expected_size"] == row["observed_size"]
                                for row in files),
        "fastq_md5_exact": all(row["expected_md5"] == row["observed_md5"]
                               for row in files),
        "pair_ids_exact": pair_metrics["discordant_pair_ids"] == 0,
        "ena_spot_count_exact": (
            pair_metrics["total_pairs"] == run["ena_read_count"]
        ),
        "sample_pairs_sufficient": pair_metrics["sampled_pairs"] >= MIN_SAMPLE_PAIRS,
        "target_is_unique_best": ordered[0][0] == target,
        "target_match_at_least_080": target_match >= MIN_TARGET_MATCH,
        "next_best_margin_at_least_002": target_match - second_best >= MIN_NEXT_MARGIN,
        "bin_breadth_at_least_095": breadth["bin_breadth"] >= MIN_BIN_BREADTH,
    }
    return {
        **{key: value for key, value in run.items() if key != "files"},
        "files": files,
        "pair_metrics": pair_metrics,
        "sample_read_kmers": len(read_codes),
        "sample_unique_read_kmers": len(read_unique),
        "assembly_match_fractions": matches,
        "ranked_assemblies": [{"accession": accession, "match_fraction": value}
                              for accession, value in ordered],
        "target_match_fraction": target_match,
        "next_best_match_fraction": second_best,
        "next_best_margin": target_match - second_best,
        "target_marker_breadth": breadth,
        "gates": gates,
        "all_pass": all(gates.values()),
    }


def run_audit(panel: dict) -> dict:
    for source, digest in panel["source_artifacts"].items():
        if sha256_path(ROOT / source) != digest:
            raise RuntimeError(f"source checksum changed: {source}")
    assembly_sequences = {}
    assembly_codes = {}
    assembly_files = {}
    for accession in ASSEMBLIES:
        path = find_assembly_path(accession)
        sequences = load_fasta(path)
        assembly_sequences[accession] = sequences
        assembly_codes[accession] = genome_code_array(sequences)
        assembly_files[accession] = {
            "path": str(path.relative_to(ROOT)),
            "sha256": sha256_path(path),
            "sequence_count": len(sequences),
            "observed_bases": sum(map(len, sequences)),
            "unique_canonical_21mers": len(assembly_codes[accession]),
        }
    runs = [audit_run(run, assembly_sequences, assembly_codes) for run in RUNS]
    aliases = [row for row in runs if row["provenance"] == "strain_alias"]
    outside = [row for row in runs
               if row["provenance"] == "exact_biosample_outside_both"]
    return {
        "schema_version": 1,
        "experiment": panel["experiment"],
        "status": "complete",
        "panel_sha256": sha256_path(PANEL),
        "assemblies": assembly_files,
        "runs": runs,
        "hde06_alias_stratum_recovered": len(aliases) == 2
        and all(row["all_pass"] for row in aliases),
        "outside_both_stratum_recovered": len(outside) == 1
        and all(row["all_pass"] for row in outside),
        "v12b_empirical_panel_recovered": all(row["all_pass"] for row in runs),
        "advance_to_caller_validation": all(row["all_pass"] for row in runs),
        "advance_to_open_world_claim": False,
        "limitations": [
            "Sequence compatibility does not merge or erase distinct BioSample records.",
            "The identity sample is deterministic but does not replace full read-to-assembly contamination analysis.",
            "V12a3 evaluates identity only and does not run the neighborhood caller.",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--freeze-panel", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    if args.freeze_panel:
        panel = freeze_panel()
        if PANEL.exists() and not args.force:
            if read_json(PANEL) != panel:
                raise SystemExit("existing V12a3 panel differs; use --force")
            print(json.dumps({"status": "already_frozen_and_unchanged"}, indent=2))
            return
        write_json(PANEL, panel)
        print(json.dumps({
            "panel": str(PANEL.relative_to(ROOT)),
            "runs": len(panel["runs"]),
            "assemblies": len(panel["assemblies"]),
        }, indent=2))
        return
    if not PANEL.exists():
        raise SystemExit("freeze V12a3 panel before sequence audit")
    if RESULT.exists() and not args.force:
        result = read_json(RESULT)
        print(json.dumps({
            "status": "existing_result_reused",
            "v12b_empirical_panel_recovered": result[
                "v12b_empirical_panel_recovered"
            ],
        }, indent=2))
        return
    result = run_audit(read_json(PANEL))
    write_json(RESULT, result)
    print(json.dumps({
        "v12b_empirical_panel_recovered": result[
            "v12b_empirical_panel_recovered"
        ],
        "runs": [{"run": row["run_accession"], "pass": row["all_pass"]}
                 for row in result["runs"]],
    }, indent=2))


if __name__ == "__main__":
    main()
