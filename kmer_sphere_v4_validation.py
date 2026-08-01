#!/usr/bin/env python3
"""V4 whole-genome branch-identifiability validation.

The expensive local graph pass emits a reusable candidate-evidence table.
All sixteen U/F/E/C configurations are evaluated on that same table.
"""

from __future__ import annotations

import argparse
import gc
import gzip
import hashlib
import json
import math
import multiprocessing
import os
import time
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path

import numpy as np

from branch_identifiability import (
    FACTORIAL_CONFIGS,
    MarkerSupportModel,
    annotate_copy_compatibility,
    configuration_by_name,
    discover_branch_candidates,
    evaluate_configuration,
    marker_model_from_fragment_pairs,
    marker_model_from_sequences,
)
from flow_band_validation import (
    LOCAL_LENGTH,
    WINDOW_LENGTH,
    Window,
    divergence_stratum,
    kmer_divergence,
    oriented_interval,
    truth_profile,
    windows_overlap,
)
from kmer_sphere_v3_validation import (
    CALL_CONFIG,
    CALL_THRESHOLD,
    CALL_WORKERS,
    MIN_CHUNK_READS,
    TRAINING_COVERAGE,
    FragmentOrigin,
    FrontendIndex,
    assign_pair,
    build_external_index,
    build_training_unitig_index,
    chunk_matches_window,
    interval_for_window,
    iter_whole_genome_pairs,
    overlaps,
    peak_rss_gb,
    truth_memberships,
)
from pilot import ReadRecord
from unitig_bubble_validation import best_graph_bubble
from whole_genome_benchmark import (
    AnchorMatch,
    Assembly,
    load_assembly,
    read_manifest,
    shared_unique_anchors,
)


V4_SEED = 20260811
V4_WINDOWS_PER_STRATUM = 4
V4_STRATA = ("low", "medium", "high")
DEVELOPMENT_REPLICATES = 3
HELDOUT_REPLICATES = 5
CONDITIONS = (
    ("major20_minor0_e002", 20, 0, 0.002),
    ("major15_minor5_e002", 15, 5, 0.002),
    ("major100_minor0_e010", 100, 0, 0.010),
    ("major95_minor5_e010", 95, 5, 0.010),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/whole_genome_panel.tsv"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=V4_SEED)
    parser.add_argument(
        "--panel-only",
        action="store_true",
        help="Freeze the v4 truth panel and exit.",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Smoke-test one standard positive development library.",
    )
    parser.add_argument(
        "--development-only",
        action="store_true",
        help="Run the frozen three-replicate development factorial.",
    )
    parser.add_argument(
        "--selection",
        type=Path,
        default=Path("results/kmer_sphere_v4_selection.json"),
        help="Locked development selection required by held-out execution.",
    )
    return parser.parse_args()


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json_gz(path: Path, payload: dict) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        json.dump(payload, handle, separators=(",", ":"))
        handle.write("\n")


def read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return json.load(handle)


def select_v4_windows(
    major: Assembly,
    minor: Assembly,
    seed: int,
    prior_panel_paths: tuple[Path, ...] = (
        Path("results/flow_band_validation.json"),
        Path("results/unitig_bubble_v2_panel.json"),
        Path("results/kmer_sphere_v3_panel.json"),
    ),
) -> tuple[list[Window], dict]:
    excluded = []
    prior_audit = {}
    for path in prior_panel_paths:
        if not path.is_file():
            raise FileNotFoundError(
                f"Frozen prior panel required for v4 exclusion: {path}"
            )
        payload = json.loads(path.read_text())
        prior_windows = payload.get("windows")
        if not isinstance(prior_windows, list):
            raise ValueError(f"No frozen windows list in {path}")
        excluded.extend(prior_windows)
        prior_audit[str(path)] = {
            "sha256": file_sha256(path),
            "windows": len(prior_windows),
        }
    matches = shared_unique_anchors(
        major.longest_contig,
        minor.longest_contig,
        max_loci=4_702,
        seed=seed,
    )
    candidates: dict[str, list[tuple[AnchorMatch, str, str, float]]] = {
        stratum: [] for stratum in V4_STRATA
    }
    available = Counter()
    for match in matches:
        if any(
            abs(match.anchor_position - int(old["anchor_position"])) < WINDOW_LENGTH
            or abs(match.target_position - int(old["target_position"])) < WINDOW_LENGTH
            for old in excluded
        ):
            continue
        try:
            left = oriented_interval(
                major.longest_contig,
                match.anchor_position,
                match.anchor_forward,
                LOCAL_LENGTH,
            )
            right = oriented_interval(
                minor.longest_contig,
                match.target_position,
                match.target_forward,
                LOCAL_LENGTH,
            )
        except ValueError:
            continue
        divergence = kmer_divergence(left, right)
        stratum = divergence_stratum(divergence)
        if stratum in candidates:
            candidates[stratum].append((match, left, right, divergence))
            available[stratum] += 1

    rng = np.random.default_rng(seed + 17)
    chosen: list[tuple[str, AnchorMatch, str, str, float]] = []
    required = 2 * V4_WINDOWS_PER_STRATUM
    for stratum in V4_STRATA:
        for index in rng.permutation(len(candidates[stratum])):
            item = candidates[stratum][int(index)]
            if any(windows_overlap(item[0], row[1]) for row in chosen):
                continue
            chosen.append((stratum, *item))
            if sum(row[0] == stratum for row in chosen) == required:
                break
        if sum(row[0] == stratum for row in chosen) < required:
            raise ValueError(f"Not enough disjoint v4 {stratum} windows")

    windows = []
    for stratum in V4_STRATA:
        group = sorted(
            (item for item in chosen if item[0] == stratum),
            key=lambda item: item[1].anchor_position,
        )
        for index, (_, match, left, right, divergence) in enumerate(group):
            split = "development" if index % 2 == 0 else "heldout"
            number = index // 2
            profile, peak = truth_profile(left, right)
            windows.append(
                Window(
                    window_id=f"v4_{split[:3]}_{stratum}_{number}",
                    split=split,
                    stratum=stratum,
                    anchor_position=match.anchor_position,
                    target_position=match.target_position,
                    divergence=divergence,
                    anchor_sequence=left,
                    target_sequence=right,
                    truth_profile=profile,
                    truth_peak_bp=peak,
                )
            )
    windows.sort(key=lambda row: (row.split, row.stratum, row.window_id))
    return windows, {
        "prior_panels": prior_audit,
        "excluded_prior_windows": len(excluded),
        "exclusion_radius_bp": WINDOW_LENGTH,
        "available_after_exclusion": dict(available),
    }


def write_panel(
    windows: list[Window],
    audit: dict,
    assemblies: dict[str, Assembly],
    path: Path,
    seed: int,
) -> None:
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v4",
        "status": "frozen_before_v4_detector_output",
        "seed": seed,
        "assemblies": {
            name: {
                "accession": assembly.entry.accession,
                "sha256": assembly.sha256,
                "length": assembly.total_length,
            }
            for name, assembly in assemblies.items()
        },
        "audit": audit,
        "windows": [asdict(window) for window in windows],
    }
    path.write_text(json.dumps(payload, indent=2) + "\n")


def neutral_stream_library(
    major: Assembly,
    minor: Assembly,
    major_coverage: int,
    minor_coverage: int,
    error_rate: float,
    seed: int,
):
    """Hide source identity in algorithm-facing fragment names."""
    rng = np.random.default_rng(seed)
    serial = 0
    for assembly, strain, coverage in (
        (major, 0, major_coverage),
        (minor, 1, minor_coverage),
    ):
        for reads, origin in iter_whole_genome_pairs(
            assembly,
            strain=strain,
            coverage=coverage,
            error_rate=error_rate,
            rng=rng,
            prefix="opaque",
        ):
            fragment = f"F{serial:09d}"
            serial += 1
            neutral = tuple(
                ReadRecord(
                    name=f"{fragment}/{read.mate}",
                    sequence=read.sequence,
                    strain=-1,
                    start=-1,
                    midpoint=-1.0,
                    mate=read.mate,
                    overlaps_variant=False,
                )
                for read in reads
            )
            yield neutral, origin


def build_paralog_challenge_assembly(
    major: Assembly,
    seed: int,
) -> tuple[Assembly, dict]:
    """Append a mutated 2 kb copy without exposing it to either index."""
    source = major.longest_contig
    rng = np.random.default_rng(seed)
    margin = 20_000
    start = int(
        rng.integers(margin, len(source) - margin - 2_000)
    )
    original = source[start : start + 2_000]
    mutated = list(original)
    positions = sorted(
        int(value)
        for value in rng.choice(2_000, size=40, replace=False)
    )
    bases = np.asarray(list("ACGT"))
    for position in positions:
        current = mutated[position]
        mutated[position] = str(rng.choice(bases[bases != current]))
    duplicate = "".join(mutated)
    digest = hashlib.sha256(
        (major.sha256 + duplicate).encode()
    ).hexdigest()
    assembly = Assembly(
        entry=major.entry,
        contig_ids=major.contig_ids + ("synthetic_paralog_2kb",),
        contigs=major.contigs + (duplicate,),
        sha256=digest,
    )
    return assembly, {
        "source_contig": major.contig_ids[
            max(
                range(len(major.contigs)),
                key=lambda item: len(major.contigs[item]),
            )
        ],
        "source_start": start,
        "duplicate_length": len(duplicate),
        "substitutions": len(positions),
        "substitution_rate": len(positions) / len(duplicate),
        "mutation_positions": positions,
        "augmented_sha256": digest,
    }


def v4_call_chunk_worker(
    task: tuple[int, list[ReadRecord]],
) -> tuple[int, int, list[dict], dict, float]:
    chunk_id, reads = task
    candidates, graph = discover_branch_candidates(
        reads,
        CALL_CONFIG,
        CALL_THRESHOLD,
    )
    return chunk_id, len(reads), candidates, graph, peak_rss_gb()


def _truth_for_chunk(
    index: FrontendIndex,
    chunk_id: int,
    windows: list[Window],
    longest_major_contig: int,
    chunk_truth_fragments: dict[int, dict[str, set[str]]],
) -> list[str]:
    if index.name == "external_pangenome":
        return [
            window.window_id
            for window in windows
            if chunk_matches_window(
                index.chunks[chunk_id],
                window,
                longest_major_contig,
            )
        ]
    return [
        window_id
        for window_id, fragments in chunk_truth_fragments[chunk_id].items()
        if len(fragments) >= CALL_CONFIG.min_fragments
    ]


def replay_factorial(row: dict) -> dict:
    """Recompute all post-graph configurations from cached candidate evidence."""
    ceiling_ids = {
        locus["window_id"]
        for locus in row["loci"]
        if locus["ceiling_called"]
    }
    expected_fraction = (
        row["minor_coverage"]
        / (row["major_coverage"] + row["minor_coverage"])
        if row["minor_coverage"]
        else None
    )
    ablations = {}
    for config in FACTORIAL_CONFIGS:
        result = evaluate_configuration(
            row["candidates"],
            config,
            row["callable_mb"],
        )
        retained = len(set(result["matched_truth"]) & ceiling_ids)
        result["ceiling_positive_loci"] = len(ceiling_ids)
        result["retained_loci"] = retained
        result["bubble_retention"] = (
            retained / len(ceiling_ids) if ceiling_ids else None
        )
        result["expected_fraction"] = expected_fraction
        result["absolute_fraction_error"] = (
            abs(result["shared_fraction"] - expected_fraction)
            if result["sample_call"]
            and result["shared_fraction"] is not None
            and expected_fraction is not None
            else None
        )
        ablations[config.name] = result
    row["ablations"] = ablations
    return row


def evaluate_frontend_library(
    index: FrontendIndex,
    marker_model: MarkerSupportModel,
    major: Assembly,
    minor: Assembly,
    windows: list[Window],
    major_coverage: int,
    minor_coverage: int,
    error_rate: float,
    seed: int,
    library_id: str,
    *,
    pair_stream=None,
    candidate_worker=v4_call_chunk_worker,
    worker_context=None,
    replay_function=replay_factorial,
) -> dict:
    started = time.perf_counter()
    longest_contigs = (
        max(range(len(major.contigs)), key=lambda item: len(major.contigs[item])),
        max(range(len(minor.contigs)), key=lambda item: len(minor.contigs[item])),
    )
    chunk_reads: dict[int, list[ReadRecord]] = defaultdict(list)
    chunk_truth_fragments: dict[int, dict[str, set[str]]] = defaultdict(
        lambda: defaultdict(set)
    )
    ceiling_reads: dict[str, list[ReadRecord]] = defaultdict(list)
    truth_fragments: dict[str, set[str]] = defaultdict(set)
    assigned_truth_fragments: dict[str, set[str]] = defaultdict(set)
    reasons: Counter[str] = Counter()
    total_pairs = 0
    assigned_pairs = 0
    mate_propagations = 0
    bounded_gap_bridges = 0

    gc_was_enabled = gc.isenabled()
    gc.disable()
    try:
        stream = pair_stream
        if stream is None:
            stream = neutral_stream_library(
                major,
                minor,
                major_coverage,
                minor_coverage,
                error_rate,
                seed,
            )
        for reads, origin in stream:
            total_pairs += 1
            fragment = reads[0].name.rsplit("/", 1)[0]
            memberships = truth_memberships(origin, windows, longest_contigs)
            for window_id in memberships:
                truth_fragments[window_id].add(fragment)
                ceiling_reads[window_id].extend(reads)

            assignment = assign_pair(reads, index)
            reasons[assignment.reason or "assigned"] += 1
            if not assignment.chunks:
                continue
            assigned_pairs += 1
            mate_propagations += int(assignment.mate_propagated)
            bounded_gap_bridges += int(assignment.bounded_gap_bridge)
            for chunk_id in assignment.chunks:
                chunk_reads[chunk_id].extend(reads)
                for window_id in memberships:
                    chunk_truth_fragments[chunk_id][window_id].add(fragment)

            for window_id in memberships:
                if index.name == "external_pangenome":
                    window = next(
                        row for row in windows if row.window_id == window_id
                    )
                    correctly_assigned = any(
                        chunk_matches_window(
                            index.chunks[chunk_id],
                            window,
                            longest_contigs[0],
                        )
                        for chunk_id in assignment.chunks
                    )
                else:
                    correctly_assigned = True
                if correctly_assigned:
                    assigned_truth_fragments[window_id].add(fragment)
            if total_pairs % 250_000 == 0:
                print(
                    f"{library_id} {index.name}: assigned "
                    f"{assigned_pairs}/{total_pairs}",
                    flush=True,
                )
    finally:
        if gc_was_enabled:
            gc.enable()

    if index.name == "reference_free_unitig":
        assigned_truth_fragments.clear()
        for per_window in chunk_truth_fragments.values():
            for window_id, fragments in per_window.items():
                if len(fragments) >= CALL_CONFIG.min_fragments:
                    assigned_truth_fragments[window_id].update(fragments)

    tasks = []
    for chunk_id, reads in sorted(chunk_reads.items()):
        if len(reads) < MIN_CHUNK_READS:
            continue
        task = (chunk_id, reads)
        if worker_context is not None:
            task = (*task, worker_context)
        tasks.append(task)
    candidate_records = []
    chunks_with_candidates = 0
    raw_graph_candidates = 0
    max_worker_rss_gb = 0.0
    context = multiprocessing.get_context("spawn")
    with context.Pool(
        processes=CALL_WORKERS,
        maxtasksperchild=250,
    ) as pool:
        for chunk_id, n_reads, candidates, graph, worker_rss in (
            pool.imap_unordered(candidate_worker, tasks, chunksize=4)
        ):
            max_worker_rss_gb = max(max_worker_rss_gb, worker_rss)
            raw_graph_candidates += graph["candidate_bubbles"]
            if not candidates:
                continue
            chunks_with_candidates += 1
            chunk = index.chunks[chunk_id]
            matched_truth = _truth_for_chunk(
                index,
                chunk_id,
                windows,
                longest_contigs[0],
                chunk_truth_fragments,
            )
            for candidate_number, candidate in enumerate(candidates):
                candidate.update(
                    {
                        "chunk_id": chunk_id,
                        "chunk_group": chunk.group,
                        "chunk_order": chunk.order,
                        "chunk_reads": n_reads,
                        "candidate_number": candidate_number,
                        "matched_truth": (
                            matched_truth if candidate["base_called"] else []
                        ),
                        "graph": graph,
                    }
                )
                annotate_copy_compatibility(candidate, marker_model)
                candidate_records.append(candidate)
            if chunks_with_candidates % 100 == 0:
                print(
                    f"{library_id} {index.name}: "
                    f"{chunks_with_candidates} candidate chunks",
                    flush=True,
                )
    candidate_records.sort(
        key=lambda row: (
            row["chunk_group"],
            row["chunk_order"],
            row["chunk_id"],
            row["candidate_number"],
        )
    )

    ceiling = {}
    loci = []
    for window in windows:
        reads = ceiling_reads.get(window.window_id, [])
        evidence, graph = best_graph_bubble(reads, CALL_CONFIG)
        ceiling_called = (
            evidence.abstain_reason is None
            and evidence.score >= CALL_THRESHOLD
        )
        ceiling[window.window_id] = {
            "called": ceiling_called,
            "reads": len(reads),
            "evidence": asdict(evidence),
            "graph": graph,
        }
        total_truth = len(truth_fragments.get(window.window_id, set()))
        assigned_truth = len(
            assigned_truth_fragments.get(window.window_id, set())
        )
        loci.append(
            {
                "window_id": window.window_id,
                "stratum": window.stratum,
                "divergence": window.divergence,
                "truth_fragments": total_truth,
                "assigned_truth_fragments": assigned_truth,
                "assignment_coverage": (
                    assigned_truth / total_truth if total_truth else 0.0
                ),
                "ceiling_called": ceiling_called,
            }
        )

    callable_mb = (
        major.total_length
        * assigned_pairs
        / max(1, total_pairs)
        / 1_000_000
    )
    row = {
        "library_id": library_id,
        "frontend": index.name,
        "seed": seed,
        "major_coverage": major_coverage,
        "minor_coverage": minor_coverage,
        "error_rate": error_rate,
        "pairs": total_pairs,
        "assigned_pairs": assigned_pairs,
        "assigned_pair_fraction": assigned_pairs / max(1, total_pairs),
        "assignment_reason_counts": dict(reasons),
        "mate_propagations": mate_propagations,
        "bounded_gap_bridges": bounded_gap_bridges,
        "callable_chunks": len(tasks),
        "chunks_with_candidates": chunks_with_candidates,
        "raw_graph_candidates": raw_graph_candidates,
        "base_called_candidates": sum(
            row["base_called"] for row in candidate_records
        ),
        "callable_mb": callable_mb,
        "loci": loci,
        "ceiling": ceiling,
        "candidates": candidate_records,
        "runtime_seconds": time.perf_counter() - started,
        "parent_peak_rss_gb": peak_rss_gb(),
        "max_worker_peak_rss_gb": max_worker_rss_gb,
        "call_workers": CALL_WORKERS,
        "peak_rss_gb": peak_rss_gb() + CALL_WORKERS * max_worker_rss_gb,
    }
    return replay_function(row)


def compact_library(row: dict) -> dict:
    return {key: value for key, value in row.items() if key != "candidates"}


def aggregate_configuration(rows: list[dict], name: str) -> dict:
    standard_negative = [
        row
        for row in rows
        if row["major_coverage"] == 20 and row["minor_coverage"] == 0
    ]
    standard_positive = [
        row
        for row in rows
        if row["major_coverage"] == 15 and row["minor_coverage"] == 5
    ]
    stress_negative = [
        row
        for row in rows
        if row["major_coverage"] == 100 and row["minor_coverage"] == 0
    ]
    stress_positive = [
        row
        for row in rows
        if row["major_coverage"] == 95 and row["minor_coverage"] == 5
    ]
    negatives = standard_negative + stress_negative
    positives = standard_positive + stress_positive
    retained = sum(
        row["ablations"][name]["retained_loci"] for row in positives
    )
    ceiling = sum(
        row["ablations"][name]["ceiling_positive_loci"] for row in positives
    )
    return {
        "configuration": name,
        "enabled_modules": configuration_by_name(name).enabled_modules,
        "maximum_negative_branches_per_mb": max(
            (
                row["ablations"][name][
                    "branch_signatures_per_callable_mb"
                ]
                for row in negatives
            ),
            default=math.inf,
        ),
        "negative_sample_calls": sum(
            row["ablations"][name]["sample_call"] for row in negatives
        ),
        "standard_positive_sample_calls": sum(
            row["ablations"][name]["sample_call"]
            for row in standard_positive
        ),
        "stress_positive_sample_calls": sum(
            row["ablations"][name]["sample_call"] for row in stress_positive
        ),
        "retained_loci": retained,
        "ceiling_positive_loci": ceiling,
        "pooled_bubble_retention": retained / ceiling if ceiling else 0.0,
    }


def development_feasibility(rows: list[dict], name: str) -> dict:
    methods = ("external_pangenome", "reference_free_unitig")
    per_method = {}
    for method in methods:
        positive = [
            row
            for row in rows
            if row["frontend"] == method
            and row["major_coverage"] == 15
            and row["minor_coverage"] == 5
        ]
        retained = sum(
            row["ablations"][name]["retained_loci"] for row in positive
        )
        ceiling = sum(
            row["ablations"][name]["ceiling_positive_loci"]
            for row in positive
        )
        retention = retained / max(1, ceiling)
        calls = sum(
            row["ablations"][name]["sample_call"] for row in positive
        )
        minimum = 0.90 if method == methods[0] else 0.80
        per_method[method] = {
            "standard_retention": retention,
            "retention_threshold": minimum,
            "standard_sample_calls": calls,
            "sample_call_threshold": 2,
            "pass": (
                len(positive) == DEVELOPMENT_REPLICATES
                and retention >= minimum
                and calls >= 2
            ),
        }
    external_positive = [
        row
        for row in rows
        if row["frontend"] == methods[0]
        and row["major_coverage"] == 15
        and row["minor_coverage"] == 5
    ]
    ceiling_called = sum(
        sum(locus["ceiling_called"] for locus in row["loci"])
        for row in external_positive
    )
    ceiling_possible = sum(len(row["loci"]) for row in external_positive)
    ceiling_rate = ceiling_called / max(1, ceiling_possible)
    return {
        "coordinate_ceiling_power": ceiling_rate,
        "coordinate_ceiling_threshold": 0.75,
        "frontends": per_method,
        "pass": (
            len(external_positive) == DEVELOPMENT_REPLICATES
            and ceiling_rate >= 0.75
            and all(row["pass"] for row in per_method.values())
        ),
    }


def select_configuration(
    rows: list[dict],
) -> tuple[str | None, list[dict], bool]:
    summaries = [
        aggregate_configuration(rows, config.name)
        | {"feasibility": development_feasibility(rows, config.name)}
        for config in FACTORIAL_CONFIGS
    ]
    feasible = [row for row in summaries if row["feasibility"]["pass"]]
    if not feasible:
        return None, summaries, False
    selected = min(
        feasible,
        key=lambda row: (
            row["maximum_negative_branches_per_mb"],
            row["negative_sample_calls"],
            -row["standard_positive_sample_calls"],
            -row["stress_positive_sample_calls"],
            -row["pooled_bubble_retention"],
            row["enabled_modules"],
            row["configuration"],
        ),
    )
    return selected["configuration"], summaries, True


def heldout_gates(rows: list[dict], selected: str) -> dict:
    methods = ("external_pangenome", "reference_free_unitig")
    gates = {}
    all_standard_positive = [
        row
        for row in rows
        if row["frontend"] == "external_pangenome"
        and row["major_coverage"] == 15
        and row["minor_coverage"] == 5
    ]
    ceiling_called = sum(
        sum(locus["ceiling_called"] for locus in row["loci"])
        for row in all_standard_positive
    )
    ceiling_possible = sum(len(row["loci"]) for row in all_standard_positive)
    ceiling_rate = ceiling_called / max(1, ceiling_possible)
    gates["coordinate_ceiling_power"] = {
        "value": ceiling_rate,
        "threshold": 0.75,
        "pass": ceiling_rate >= 0.75,
    }
    for method in methods:
        subset = [row for row in rows if row["frontend"] == method]
        standard_positive = [
            row
            for row in subset
            if row["major_coverage"] == 15 and row["minor_coverage"] == 5
        ]
        stress_positive = [
            row
            for row in subset
            if row["major_coverage"] == 95 and row["minor_coverage"] == 5
        ]
        standard_negative = [
            row
            for row in subset
            if row["major_coverage"] == 20 and row["minor_coverage"] == 0
        ]
        stress_negative = [
            row
            for row in subset
            if row["major_coverage"] == 100 and row["minor_coverage"] == 0
        ]
        retained = sum(
            row["ablations"][selected]["retained_loci"]
            for row in standard_positive
        )
        ceiling = sum(
            row["ablations"][selected]["ceiling_positive_loci"]
            for row in standard_positive
        )
        retention = retained / max(1, ceiling)
        minimum_retention = 0.90 if method == methods[0] else 0.80
        gates[f"{method}_standard_retention"] = {
            "value": retention,
            "threshold": minimum_retention,
            "pass": retention >= minimum_retention,
        }
        for label, condition, minimum in (
            ("standard_positive_calls", standard_positive, 4),
            ("stress_positive_calls", stress_positive, 3),
        ):
            calls = sum(
                row["ablations"][selected]["sample_call"] for row in condition
            )
            gates[f"{method}_{label}"] = {
                "value": calls,
                "threshold": minimum,
                "pass": calls >= minimum,
            }
        for label, condition in (
            ("standard_negative_calls", standard_negative),
            ("stress_negative_calls", stress_negative),
        ):
            calls = sum(
                row["ablations"][selected]["sample_call"] for row in condition
            )
            gates[f"{method}_{label}"] = {
                "value": calls,
                "threshold": 0,
                "pass": calls == 0,
            }
        negative_rates = [
            row["ablations"][selected][
                "branch_signatures_per_callable_mb"
            ]
            for row in standard_negative + stress_negative
        ]
        maximum_rate = max(negative_rates, default=math.inf)
        gates[f"{method}_negative_branches_per_mb"] = {
            "value": maximum_rate,
            "threshold": 0.50,
            "pass": maximum_rate <= 0.50,
        }
        called_positive = [
            row["ablations"][selected]
            for row in standard_positive + stress_positive
            if row["ablations"][selected]["sample_call"]
        ]
        errors = [
            row["absolute_fraction_error"]
            for row in called_positive
            if row["absolute_fraction_error"] is not None
        ]
        cvs = [
            row["abundance_cv"]
            for row in called_positive
            if row["abundance_cv"] is not None
        ]
        median_error = float(np.median(errors)) if errors else math.inf
        median_cv = float(np.median(cvs)) if cvs else math.inf
        gates[f"{method}_fraction_error"] = {
            "value": median_error if math.isfinite(median_error) else None,
            "threshold": 0.05,
            "pass": median_error <= 0.05,
        }
        gates[f"{method}_abundance_cv"] = {
            "value": median_cv if math.isfinite(median_cv) else None,
            "threshold": 0.35,
            "pass": median_cv <= 0.35,
        }
        peak = max((row["peak_rss_gb"] for row in subset), default=math.inf)
        gates[f"{method}_peak_rss_gb"] = {
            "value": peak,
            "threshold": 16.0,
            "pass": peak < 16.0,
        }
    all_pass = all(row["pass"] for row in gates.values())
    return {
        "evaluated": True,
        "selected_configuration": selected,
        "all_pass": all_pass,
        "expand_panel": all_pass,
        "gates": gates,
    }


def build_or_load_marker_models(
    major: Assembly,
    outdir: Path,
    seed: int,
    training_coverage: int,
) -> dict[str, MarkerSupportModel]:
    external_path = outdir / "kmer_sphere_v4_external_markers.npz"
    training_path = outdir / (
        f"kmer_sphere_v4_training_markers_{training_coverage}x.npz"
    )
    if external_path.is_file():
        external = MarkerSupportModel.load(external_path)
    else:
        print("building external exact 21-mer copy model", flush=True)
        external = marker_model_from_sequences(
            major.contigs,
            kmer=CALL_CONFIG.kmer,
            source="external_pangenome",
        )
        external.save(external_path)
    if training_path.is_file():
        training = MarkerSupportModel.load(training_path)
    else:
        print(
            f"building {training_coverage}x training-fragment marker model",
            flush=True,
        )
        training = marker_model_from_fragment_pairs(
            iter_whole_genome_pairs(
                major,
                strain=0,
                coverage=training_coverage,
                error_rate=0.002,
                rng=np.random.default_rng(seed + 101),
                prefix="training",
            ),
            kmer=CALL_CONFIG.kmer,
            source="reference_free_unitig",
        )
        training.save(training_path)
    return {
        "external_pangenome": external,
        "reference_free_unitig": training,
    }


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    entries = read_manifest(args.manifest, Path("."))
    assemblies = {
        entry.isolate: load_assembly(entry)
        for entry in entries
        if entry.isolate in {"HDE06", "HDE04"}
    }
    major, minor = assemblies["HDE06"], assemblies["HDE04"]
    windows, panel_audit = select_v4_windows(major, minor, args.seed)
    panel_path = args.outdir / "kmer_sphere_v4_panel.json"
    write_panel(windows, panel_audit, assemblies, panel_path, args.seed)
    print(f"wrote frozen panel: {panel_path}", flush=True)
    if args.panel_only:
        return

    split = "development" if (args.quick or args.development_only) else "heldout"
    selected_windows = [row for row in windows if row.split == split]
    training_coverage = 2 if args.quick else TRAINING_COVERAGE
    external = build_external_index(major)
    reference_free = build_training_unitig_index(
        major,
        coverage=training_coverage,
        seed=args.seed + 101,
    )
    indexes = {
        external.name: external,
        reference_free.name: reference_free,
    }
    marker_models = build_or_load_marker_models(
        major, args.outdir, args.seed, training_coverage
    )

    if args.quick:
        conditions = (CONDITIONS[1],)
        replicates = 1
        suffix = "quick"
    elif args.development_only:
        conditions = CONDITIONS
        replicates = DEVELOPMENT_REPLICATES
        suffix = "development"
    else:
        if not args.selection.is_file():
            raise FileNotFoundError(
                "Held-out execution requires the locked development selection: "
                f"{args.selection}"
            )
        conditions = CONDITIONS
        replicates = HELDOUT_REPLICATES
        suffix = "heldout"

    cache_dir = args.outdir / f"kmer_sphere_v4_{suffix}_cache"
    cache_dir.mkdir(exist_ok=True)
    rows = []
    for condition_index, (name, major_cov, minor_cov, error) in enumerate(
        conditions
    ):
        for replicate in range(replicates):
            library_seed = (
                args.seed
                + (20_000 if split == "heldout" else 2_000)
                + condition_index * 100
                + replicate
            )
            library_id = f"{split}_{name}_r{replicate}"
            for frontend, index in indexes.items():
                cache_path = cache_dir / f"{library_id}_{frontend}.json.gz"
                if cache_path.is_file():
                    print(f"loading cache {cache_path}", flush=True)
                    row = read_json_gz(cache_path)
                    replay_factorial(row)
                    write_json_gz(cache_path, row)
                else:
                    print(f"starting {library_id} / {frontend}", flush=True)
                    row = evaluate_frontend_library(
                        index,
                        marker_models[frontend],
                        major,
                        minor,
                        selected_windows,
                        major_cov,
                        minor_cov,
                        error,
                        library_seed,
                        library_id,
                    )
                    write_json_gz(cache_path, row)
                rows.append(row)
                gc.collect()

    secondary_rows = []
    paralog_audit = None
    if args.development_only:
        augmented, paralog_audit = build_paralog_challenge_assembly(
            major, args.seed + 2_901
        )
        challenge_id = "development_synthetic_paralog_major20_e002_r0"
        challenge_dir = (
            args.outdir / "kmer_sphere_v4_development_paralog_cache"
        )
        challenge_dir.mkdir(exist_ok=True)
        for frontend, index in indexes.items():
            cache_path = challenge_dir / f"{challenge_id}_{frontend}.json.gz"
            if cache_path.is_file():
                print(f"loading cache {cache_path}", flush=True)
                row = read_json_gz(cache_path)
                replay_factorial(row)
                write_json_gz(cache_path, row)
            else:
                print(f"starting {challenge_id} / {frontend}", flush=True)
                row = evaluate_frontend_library(
                    index,
                    marker_models[frontend],
                    augmented,
                    minor,
                    [],
                    20,
                    0,
                    0.002,
                    args.seed + 2_900,
                    challenge_id,
                )
                write_json_gz(cache_path, row)
            row["secondary_challenge"] = "synthetic_paralog"
            secondary_rows.append(row)
            gc.collect()

    candidate_path = args.outdir / f"kmer_sphere_v4_{suffix}_candidates.json.gz"
    write_json_gz(
        candidate_path,
        {
            "schema_version": 1,
            "experiment": "kmer_sphere_v4",
            "split": split,
            "libraries": rows,
            "secondary_challenges": secondary_rows,
        },
    )
    candidate_checksum = file_sha256(candidate_path)

    selection_payload = None
    gates = {
        "evaluated": False,
        "reason": "quick_smoke_has_no_selection_or_heldout_gate",
    }
    if args.development_only:
        selected, summaries, advance = select_configuration(rows)
        selection_payload = {
            "schema_version": 1,
            "experiment": "kmer_sphere_v4",
            "status": "locked_before_heldout",
            "seed": args.seed,
            "panel_sha256": file_sha256(panel_path),
            "development_candidates": str(candidate_path),
            "development_candidates_sha256": candidate_checksum,
            "selected_configuration": selected,
            "advance_to_heldout": advance,
            "selection_rule": (
                "lexicographic: max negative rate, negative calls, standard "
                "calls, stress calls, retention, parsimony, name"
            ),
            "factorial": summaries,
        }
        args.selection.write_text(json.dumps(selection_payload, indent=2) + "\n")
        gates = {
            "evaluated": False,
            "reason": "heldout_gates_are_not_evaluated_on_development",
            "selected_configuration": selected,
        }
    elif not args.quick:
        selection_payload = json.loads(args.selection.read_text())
        if selection_payload.get("seed") != args.seed:
            raise ValueError("Selection seed does not match held-out seed")
        if selection_payload.get("panel_sha256") != file_sha256(panel_path):
            raise ValueError("Selection panel checksum does not match")
        development_candidates = Path(
            selection_payload.get("development_candidates", "")
        )
        if not development_candidates.is_file():
            raise FileNotFoundError(
                "Locked development candidate table is missing: "
                f"{development_candidates}"
            )
        if selection_payload.get(
            "development_candidates_sha256"
        ) != file_sha256(development_candidates):
            raise ValueError(
                "Locked development candidate-table checksum does not match"
            )
        if not selection_payload.get("advance_to_heldout", False):
            raise ValueError(
                "Development found no feasible configuration; held-out "
                "execution is forbidden by the frozen stopping rule"
            )
        selected = selection_payload["selected_configuration"]
        assert selected is not None
        configuration_by_name(selected)
        gates = heldout_gates(rows, selected)

    result = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v4",
        "status": "quick_development" if args.quick else split,
        "preregistration": "docs/kmer-sphere-v4-preregistration.md",
        "panel": str(panel_path),
        "panel_sha256": file_sha256(panel_path),
        "candidate_table": str(candidate_path),
        "candidate_table_sha256": candidate_checksum,
        "leakage_audit": {
            "algorithm_inputs": [
                "opaque fragment identifiers",
                "read sequences",
                "mate numbers",
            ],
            "read_name_source_leakage": False,
            "external_copy_model": "exact canonical HDE06 21-mer multiplicity",
            "reference_free_copy_model": (
                "distinct-fragment canonical 21-mer support in independent "
                "unlabeled HDE06 training reads"
            ),
            "forbidden": [
                "HDE04 sequence",
                "strain labels",
                "simulator coordinates",
                "truth-window coordinates",
            ],
            "evaluation_only": [
                "origin strain",
                "origin interval",
                "truth-window membership",
            ],
        },
        "parameters": {
            "seed": args.seed,
            "call_config": asdict(CALL_CONFIG),
            "call_threshold": CALL_THRESHOLD,
            "training_coverage": training_coverage,
            "conditions": [
                {
                    "name": name,
                    "major_coverage": major_cov,
                    "minor_coverage": minor_cov,
                    "error_rate": error,
                }
                for name, major_cov, minor_cov, error in conditions
            ],
            "replicates": replicates,
            "factorial_configurations": [
                asdict(config) | {"name": config.name}
                for config in FACTORIAL_CONFIGS
            ],
        },
        "marker_models": {
            name: {
                "source": model.source,
                "kmer": model.kmer,
                "markers": len(model.codes),
                "single_copy_mode": model.single_copy_mode,
            }
            for name, model in marker_models.items()
        },
        "indexes": {
            name: index.diagnostics for name, index in indexes.items()
        },
        "libraries": [compact_library(row) for row in rows],
        "secondary_challenges": {
            "synthetic_paralog": {
                "audit": paralog_audit,
                "libraries": [
                    compact_library(row) for row in secondary_rows
                ],
            }
            if paralog_audit is not None
            else None
        },
        "selection": selection_payload,
        "gates": gates,
        "peak_rss_gb": max(
            [peak_rss_gb()]
            + [
                row["peak_rss_gb"]
                for row in rows + secondary_rows
            ]
        ),
    }
    result_path = args.outdir / f"kmer_sphere_v4_{suffix}.json"
    result_path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"wrote {candidate_path} ({candidate_checksum})", flush=True)
    print(f"wrote {result_path}", flush=True)
    if selection_payload is not None and args.development_only:
        print(
            "locked development selection: "
            f"{selection_payload['selected_configuration']}; "
            f"advance={selection_payload['advance_to_heldout']}",
            flush=True,
        )


if __name__ == "__main__":
    main()
