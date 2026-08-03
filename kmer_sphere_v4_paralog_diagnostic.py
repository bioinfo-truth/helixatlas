#!/usr/bin/env python3
"""Attribute frozen v4 paralog-control candidates to synthetic source reads.

This is an evaluation-only replay. It regenerates the deterministic control
library, assigns reads to the frozen frontend, and annotates the already
discovered candidate table. It does not rerun discovery or alter the locked
development selection.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

from branch_identifiability import (
    FACTORIAL_CONFIGS,
    _marker_observations,
    candidate_passes,
    deduplicate_candidates,
)
from kmer_sphere_v3_validation import (
    CALL_CONFIG,
    TRAINING_COVERAGE,
    assign_pair,
    build_external_index,
    build_training_unitig_index,
)
from kmer_sphere_v4_validation import (
    V4_SEED,
    build_paralog_challenge_assembly,
    neutral_stream_library,
)
from whole_genome_benchmark import load_assembly, read_manifest


CHALLENGE_ID = "development_synthetic_paralog_major20_e002_r0"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/whole_genome_panel.tsv"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=V4_SEED)
    return parser.parse_args()


def read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return json.load(handle)


def write_json_gz(path: Path, payload: dict) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        json.dump(payload, handle, separators=(",", ":"))
        handle.write("\n")


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def supports_synthetic_pair(origin_counts: dict) -> bool:
    """Require the two graph paths to be supported by opposite source copies."""
    minimum = CALL_CONFIG.min_fragments
    return (
        origin_counts["alternate_synthetic"] >= minimum
        and origin_counts["dominant_source"] >= minimum
    ) or (
        origin_counts["dominant_synthetic"] >= minimum
        and origin_counts["alternate_source"] >= minimum
    )


def annotate_frontend(
    row: dict,
    index,
    augmented,
    minor,
    source_contig: int,
    source_start: int,
) -> dict:
    candidates_by_chunk: dict[int, list[dict]] = defaultdict(list)
    for candidate in row["candidates"]:
        candidates_by_chunk[int(candidate["chunk_id"])].append(candidate)

    chunk_reads = defaultdict(list)
    synthetic_fragments: set[str] = set()
    source_fragments: set[str] = set()
    assigned_synthetic: set[str] = set()
    assigned_source: set[str] = set()
    synthetic_contig = len(augmented.contigs) - 1
    source_end = source_start + 2_000

    for reads, origin in neutral_stream_library(
        augmented,
        minor,
        major_coverage=20,
        minor_coverage=0,
        error_rate=0.002,
        seed=int(row["seed"]),
    ):
        fragment = reads[0].name.rsplit("/", 1)[0]
        is_synthetic = origin.strain == 0 and origin.contig == synthetic_contig
        is_source = (
            origin.strain == 0
            and origin.contig == source_contig
            and origin.end > source_start
            and origin.start < source_end
        )
        if is_synthetic:
            synthetic_fragments.add(fragment)
        if is_source:
            source_fragments.add(fragment)
        assignment = assign_pair(reads, index)
        if assignment.chunks:
            if is_synthetic:
                assigned_synthetic.add(fragment)
            if is_source:
                assigned_source.add(fragment)
        for chunk_id in assignment.chunks:
            if chunk_id in candidates_by_chunk:
                chunk_reads[chunk_id].extend(reads)

    for candidate in row["candidates"]:
        reads = chunk_reads[int(candidate["chunk_id"])]
        alternate = _marker_observations(
            reads, set(candidate["alternate_specific_markers"])
        )["fragments"]
        dominant = _marker_observations(
            reads, set(candidate["dominant_specific_markers"])
        )["fragments"]
        counts = {
            "alternate_synthetic": len(alternate & synthetic_fragments),
            "alternate_source": len(alternate & source_fragments),
            "dominant_synthetic": len(dominant & synthetic_fragments),
            "dominant_source": len(dominant & source_fragments),
        }
        candidate["evaluation_origin_support"] = counts
        candidate["matched_synthetic_paralog"] = supports_synthetic_pair(counts)

    ablations = {}
    for config in FACTORIAL_CONFIGS:
        matched = [
            candidate
            for candidate in row["candidates"]
            if candidate["matched_synthetic_paralog"]
            and candidate_passes(candidate, config)[0]
        ]
        matched_loci = deduplicate_candidates(matched, config)
        ablations[config.name] = {
            "eligible_synthetic_candidates": len(matched),
            "synthetic_paralog_loci": len(matched_loci),
            "synthetic_paralog_detected": bool(matched_loci),
            "sample_call": row["ablations"][config.name]["sample_call"],
            "all_deduplicated_loci": row["ablations"][config.name][
                "deduplicated_loci"
            ],
        }

    return {
        "library_id": row["library_id"],
        "frontend": row["frontend"],
        "seed": row["seed"],
        "synthetic_fragments": len(synthetic_fragments),
        "assigned_synthetic_fragments": len(assigned_synthetic),
        "source_fragments": len(source_fragments),
        "assigned_source_fragments": len(assigned_source),
        "ablations": ablations,
        "candidates": row["candidates"],
    }


def main() -> None:
    args = parse_args()
    entries = read_manifest(args.manifest, Path("."))
    assemblies = {
        entry.isolate: load_assembly(entry)
        for entry in entries
        if entry.isolate in {"HDE06", "HDE04"}
    }
    major, minor = assemblies["HDE06"], assemblies["HDE04"]
    augmented, audit = build_paralog_challenge_assembly(
        major, args.seed + 2_901
    )
    source_contig = max(
        range(len(major.contigs)),
        key=lambda item: len(major.contigs[item]),
    )
    indexes = {
        "external_pangenome": build_external_index(major),
        "reference_free_unitig": build_training_unitig_index(
            major,
            coverage=TRAINING_COVERAGE,
            seed=args.seed + 101,
        ),
    }
    cache_dir = args.outdir / "kmer_sphere_v4_development_paralog_cache"
    selection_path = args.outdir / "kmer_sphere_v4_selection.json"
    if not selection_path.is_file():
        raise FileNotFoundError(
            f"Locked v4 selection is required: {selection_path}"
        )
    selection_sha256 = file_sha256(selection_path)
    libraries = []
    source_checksums = {}
    for frontend, index in indexes.items():
        source = cache_dir / f"{CHALLENGE_ID}_{frontend}.json.gz"
        row = read_json_gz(source)
        source_checksums[str(source)] = file_sha256(source)
        libraries.append(
            annotate_frontend(
                row,
                index,
                augmented,
                minor,
                source_contig,
                int(audit["source_start"]),
            )
        )

    candidate_path = (
        args.outdir / "kmer_sphere_v4_paralog_diagnostic_candidates.json.gz"
    )
    write_json_gz(
        candidate_path,
        {
            "schema_version": 1,
            "experiment": "kmer_sphere_v4_paralog_diagnostic",
            "evaluation_only": True,
            "locked_selection": str(selection_path),
            "locked_selection_sha256": selection_sha256,
            "source_candidate_checksums": source_checksums,
            "audit": audit,
            "libraries": libraries,
        },
    )
    compact = [
        {key: value for key, value in row.items() if key != "candidates"}
        for row in libraries
    ]
    result = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v4_paralog_diagnostic",
        "status": "development_mechanism_control",
        "evaluation_only": True,
        "selection_unchanged": True,
        "locked_selection": str(selection_path),
        "locked_selection_sha256": selection_sha256,
        "audit": audit,
        "source_candidate_checksums": source_checksums,
        "candidate_table": str(candidate_path),
        "candidate_table_sha256": file_sha256(candidate_path),
        "libraries": compact,
    }
    result_path = args.outdir / "kmer_sphere_v4_paralog_diagnostic.json"
    result_path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"wrote {candidate_path}")
    print(f"wrote {result_path}")


if __name__ == "__main__":
    main()
