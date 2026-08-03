#!/usr/bin/env python3
"""V5 candidate-path whole-genome validation.

P/G/L/B are replayed on one frozen candidate table.  Development locks one
configuration before any new held-out library is generated or inspected.
"""

from __future__ import annotations

import argparse
import copy
import gc
import hashlib
import json
import math
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path

import numpy as np

from branch_identifiability import (
    MarkerSupportModel,
    marker_model_from_fragment_pairs,
    marker_model_from_sequences,
)
from branch_path_identifiability import (
    PATH_CONFIGS,
    annotate_path_evidence,
    annotate_path_localization,
    candidate_context,
    evaluate_path_configuration,
    exact_context_counts,
    path_configuration_by_name,
    permute_candidate_phasing,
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
    TRAINING_COVERAGE,
    FragmentOrigin,
    build_external_index,
    build_training_unitig_index,
    iter_whole_genome_pairs,
    peak_rss_gb,
)
from kmer_sphere_v4_validation import (
    CONDITIONS,
    build_paralog_challenge_assembly,
    evaluate_frontend_library,
    file_sha256,
    neutral_stream_library,
    read_json_gz,
    write_json_gz,
)
from pilot import ReadRecord, reverse_complement
from branch_identifiability import discover_branch_candidates
from whole_genome_benchmark import (
    AnchorMatch,
    Assembly,
    load_assembly,
    read_manifest,
    shared_unique_anchors,
)


V5_SEED = 20260818
V5_WINDOWS_PER_STRATUM = 6
V5_STRATA = ("medium", "high")
DEVELOPMENT_REPLICATES = 3
HELDOUT_REPLICATES = 5
PREREGISTRATION = "docs/kmer-sphere-v5-preregistration.md"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest", type=Path, default=Path("data/whole_genome_panel.tsv")
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=V5_SEED)
    parser.add_argument("--panel-only", action="store_true")
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--development-only", action="store_true")
    parser.add_argument(
        "--selection",
        type=Path,
        default=Path("results/kmer_sphere_v5_selection.json"),
    )
    return parser.parse_args()


def select_v5_windows(
    major: Assembly,
    minor: Assembly,
    seed: int,
    prior_panel_paths: tuple[Path, ...] = (
        Path("results/flow_band_validation.json"),
        Path("results/unitig_bubble_v2_panel.json"),
        Path("results/kmer_sphere_v3_panel.json"),
        Path("results/kmer_sphere_v4_panel.json"),
    ),
) -> tuple[list[Window], dict]:
    excluded = []
    prior_audit = {}
    for path in prior_panel_paths:
        if not path.is_file():
            raise FileNotFoundError(f"Frozen prior panel required: {path}")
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
        stratum: [] for stratum in V5_STRATA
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
                major.longest_contig, match.anchor_position, match.anchor_forward, LOCAL_LENGTH
            )
            right = oriented_interval(
                minor.longest_contig, match.target_position, match.target_forward, LOCAL_LENGTH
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
    required = 2 * V5_WINDOWS_PER_STRATUM
    for stratum in V5_STRATA:
        for index in rng.permutation(len(candidates[stratum])):
            item = candidates[stratum][int(index)]
            if any(windows_overlap(item[0], row[1]) for row in chosen):
                continue
            chosen.append((stratum, *item))
            if sum(row[0] == stratum for row in chosen) == required:
                break
        if sum(row[0] == stratum for row in chosen) < required:
            raise ValueError(f"Not enough disjoint v5 {stratum} windows")
    windows = []
    for stratum in V5_STRATA:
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
                    window_id=f"v5_{split[:3]}_{stratum}_{number}",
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
    windows: list[Window], audit: dict, assemblies: dict[str, Assembly], path: Path, seed: int
) -> None:
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v5",
        "status": "frozen_before_v5_candidate_annotation",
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


def build_or_load_marker_models(
    major: Assembly, outdir: Path, seed: int
) -> dict[str, MarkerSupportModel]:
    external_path = outdir / "kmer_sphere_v5_external_markers.npz"
    training_path = outdir / "kmer_sphere_v5_training_markers_8x.npz"
    if external_path.is_file():
        external = MarkerSupportModel.load(external_path)
    else:
        external = marker_model_from_sequences(
            major.contigs, kmer=CALL_CONFIG.kmer, source="external_pangenome"
        )
        external.save(external_path)
    if training_path.is_file():
        training = MarkerSupportModel.load(training_path)
    else:
        training = marker_model_from_fragment_pairs(
            iter_whole_genome_pairs(
                major,
                strain=0,
                coverage=TRAINING_COVERAGE,
                error_rate=0.002,
                rng=np.random.default_rng(seed + 101),
                prefix="training",
            ),
            kmer=CALL_CONFIG.kmer,
            source="reference_free_unitig",
        )
        training.save(training_path)
    return {"external_pangenome": external, "reference_free_unitig": training}


def v5_call_chunk_worker(task):
    chunk_id, reads, error_rate = task
    candidates, graph = discover_branch_candidates(reads, CALL_CONFIG, CALL_THRESHOLD)
    for candidate in candidates:
        annotate_path_evidence(candidate, reads, error_rate)
    return chunk_id, len(reads), candidates, graph, peak_rss_gb()


def replay_path_factorial(row: dict) -> dict:
    ceiling_ids = {
        locus["window_id"] for locus in row["loci"] if locus["ceiling_called"]
    }
    expected_fraction = (
        row["minor_coverage"] / (row["major_coverage"] + row["minor_coverage"])
        if row["minor_coverage"]
        else None
    )
    ablations = {}
    for config in PATH_CONFIGS:
        result = evaluate_path_configuration(row["candidates"], config, row["callable_mb"])
        retained = len(set(result["matched_truth"]) & ceiling_ids)
        result.update(
            {
                "ceiling_positive_loci": len(ceiling_ids),
                "retained_loci": retained,
                "bubble_retention": retained / len(ceiling_ids) if ceiling_ids else None,
                "expected_fraction": expected_fraction,
                "absolute_fraction_error": (
                    abs(result["shared_fraction"] - expected_fraction)
                    if result["sample_call"]
                    and result["shared_fraction"] is not None
                    and expected_fraction is not None
                    else None
                ),
            }
        )
        ablations[config.name] = result
    row["ablations"] = ablations
    return row


def add_path_localization(
    row: dict,
    model: MarkerSupportModel,
    major: Assembly,
) -> dict:
    if model.source == "external_pangenome":
        contexts = [candidate_context(candidate) for candidate in row["candidates"]]
        counts = exact_context_counts(contexts, major.contigs)
        for candidate, context, count in zip(
            row["candidates"], contexts, counts, strict=True
        ):
            candidate["path_localization"] = {
                "source": model.source,
                "context": context,
                "exact_context_count": count,
                "compatible": count == 1,
            }
    else:
        for candidate in row["candidates"]:
            annotate_path_localization(candidate, model, None)
    return replay_path_factorial(row)


def compact_library(row: dict) -> dict:
    return {key: value for key, value in row.items() if key != "candidates"}


def neutralize_pairs(pairs):
    for serial, (reads, origin) in enumerate(pairs):
        fragment = f"F{serial:09d}"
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


def _replace_base(sequence: str, index: int, base: str) -> str:
    return sequence[:index] + base + sequence[index + 1 :]


def clustered_error_stream(
    major: Assembly, *, coverage: int, error_rate: float, seed: int
):
    rng = np.random.default_rng(seed)
    longest = max(range(len(major.contigs)), key=lambda i: len(major.contigs[i]))
    start = int(rng.integers(20_000, len(major.contigs[longest]) - 22_000))
    positions = (start + 970, start + 1_010)
    alternatives = {}
    for position in positions:
        reference = major.contigs[longest][position]
        alternatives[position] = next(base for base in "ACGT" if base != reference)
    pairs = iter_whole_genome_pairs(
        major,
        strain=0,
        coverage=coverage,
        error_rate=error_rate,
        rng=rng,
        prefix="clustered",
    )
    serial = 0
    for reads, origin in pairs:
        selected = rng.random() < 0.05
        transformed = []
        for read in reads:
            sequence = read.sequence
            if selected and origin.contig == longest:
                for position, alternate in alternatives.items():
                    if read.mate == 1:
                        index = position - origin.start
                        base = alternate
                    else:
                        index = origin.end - 1 - position
                        base = reverse_complement(alternate)
                    if 0 <= index < len(sequence):
                        sequence = _replace_base(sequence, index, base)
            transformed.append(
                ReadRecord(
                    name=f"F{serial:09d}/{read.mate}",
                    sequence=sequence,
                    strain=-1,
                    start=-1,
                    midpoint=-1.0,
                    mate=read.mate,
                    overlaps_variant=False,
                )
            )
        serial += 1
        yield tuple(transformed), origin


def heterogeneous_stream(
    major: Assembly,
    minor: Assembly,
    *,
    seed: int,
    error_rate: float = 0.002,
):
    rng = np.random.default_rng(seed)
    serial = 0
    for reads, origin in iter_whole_genome_pairs(
        major,
        strain=0,
        coverage=15,
        error_rate=error_rate,
        rng=rng,
        prefix="heterogeneous_major",
    ):
        fragment = f"F{serial:09d}"
        serial += 1
        yield tuple(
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
        ), origin
    for reads, origin in iter_whole_genome_pairs(
        minor,
        strain=1,
        coverage=10,
        error_rate=error_rate,
        rng=rng,
        prefix="heterogeneous_minor",
    ):
        probability = 0.1 if (origin.start // 100_000) % 2 == 0 else 0.9
        if rng.random() > probability:
            continue
        fragment = f"F{serial:09d}"
        serial += 1
        yield tuple(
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
        ), origin


def permuted_control(row: dict, seed: int) -> dict:
    output = copy.deepcopy(row)
    output["library_id"] = row["library_id"] + "_phase_permuted"
    output["mechanism_control"] = "phase_permuted"
    for index, candidate in enumerate(output["candidates"]):
        output["candidates"][index] = permute_candidate_phasing(
            candidate, seed + 10_007 * index + int(candidate["chunk_id"])
        )
    return replay_path_factorial(output)


def evaluate_one(
    *,
    index,
    model,
    major,
    minor,
    windows,
    major_coverage,
    minor_coverage,
    error_rate,
    seed,
    library_id,
    pair_stream=None,
    localization_major=None,
):
    row = evaluate_frontend_library(
        index,
        model,
        major,
        minor,
        windows,
        major_coverage,
        minor_coverage,
        error_rate,
        seed,
        library_id,
        pair_stream=pair_stream,
        candidate_worker=v5_call_chunk_worker,
        worker_context=error_rate,
        replay_function=lambda value: value,
    )
    return add_path_localization(row, model, localization_major or major)


def configuration_summary(rows: list[dict], controls: list[dict], name: str) -> dict:
    standard_positive = [
        row for row in rows if row["major_coverage"] == 15 and row["minor_coverage"] == 5
    ]
    stress_positive = [
        row for row in rows if row["major_coverage"] == 95 and row["minor_coverage"] == 5
    ]
    core_negative = [row for row in rows if row["minor_coverage"] == 0]
    negative_controls = core_negative + [
        row
        for row in controls
        if row.get("mechanism_control") in {"synthetic_paralog", "clustered_error", "phase_permuted"}
    ]
    heterogeneous = [
        row for row in controls if row.get("mechanism_control") == "heterogeneous_abundance"
    ]
    positives = standard_positive + stress_positive
    retained = sum(row["ablations"][name]["retained_loci"] for row in positives)
    ceiling = sum(row["ablations"][name]["ceiling_positive_loci"] for row in positives)
    return {
        "configuration": name,
        "enabled_modules": path_configuration_by_name(name).enabled_modules,
        "maximum_negative_branches_per_mb": max(
            (row["ablations"][name]["branch_signatures_per_callable_mb"] for row in negative_controls),
            default=math.inf,
        ),
        "negative_sample_calls": sum(row["ablations"][name]["sample_call"] for row in negative_controls),
        "heterogeneous_sample_calls": sum(row["ablations"][name]["sample_call"] for row in heterogeneous),
        "standard_positive_sample_calls": sum(row["ablations"][name]["sample_call"] for row in standard_positive),
        "stress_positive_sample_calls": sum(row["ablations"][name]["sample_call"] for row in stress_positive),
        "retained_loci": retained,
        "ceiling_positive_loci": ceiling,
        "pooled_bubble_retention": retained / max(1, ceiling),
    }


def development_feasibility(rows: list[dict], name: str) -> dict:
    per_frontend = {}
    for frontend, threshold in (("external_pangenome", 0.90), ("reference_free_unitig", 0.80)):
        subset = [
            row
            for row in rows
            if row["frontend"] == frontend
            and row["major_coverage"] == 15
            and row["minor_coverage"] == 5
        ]
        retained = sum(row["ablations"][name]["retained_loci"] for row in subset)
        ceiling = sum(row["ablations"][name]["ceiling_positive_loci"] for row in subset)
        calls = sum(row["ablations"][name]["sample_call"] for row in subset)
        retention = retained / max(1, ceiling)
        per_frontend[frontend] = {
            "retention": retention,
            "retention_threshold": threshold,
            "sample_calls": calls,
            "sample_call_threshold": 2,
            "pass": len(subset) == DEVELOPMENT_REPLICATES and retention >= threshold and calls >= 2,
        }
    external = [
        row
        for row in rows
        if row["frontend"] == "external_pangenome"
        and row["major_coverage"] == 15
        and row["minor_coverage"] == 5
    ]
    ceiling_called = sum(sum(locus["ceiling_called"] for locus in row["loci"]) for row in external)
    ceiling_possible = sum(len(row["loci"]) for row in external)
    ceiling_power = ceiling_called / max(1, ceiling_possible)
    return {
        "coordinate_ceiling_power": ceiling_power,
        "coordinate_ceiling_threshold": 0.75,
        "frontends": per_frontend,
        "pass": ceiling_power >= 0.75 and all(value["pass"] for value in per_frontend.values()),
    }


def select_configuration(rows: list[dict], controls: list[dict]):
    summaries = [
        configuration_summary(rows, controls, config.name)
        | {"feasibility": development_feasibility(rows, config.name)}
        for config in PATH_CONFIGS
    ]
    feasible = [row for row in summaries if row["feasibility"]["pass"]]
    if not feasible:
        return None, summaries, False
    selected = min(
        feasible,
        key=lambda row: (
            row["maximum_negative_branches_per_mb"],
            row["negative_sample_calls"],
            row["heterogeneous_sample_calls"],
            -row["stress_positive_sample_calls"],
            -row["standard_positive_sample_calls"],
            -row["pooled_bubble_retention"],
            row["enabled_modules"],
            row["configuration"],
        ),
    )
    return selected["configuration"], summaries, True


def heldout_gates(rows: list[dict], controls: list[dict], selected: str) -> dict:
    gates = {}
    external_positive = [
        row
        for row in rows
        if row["frontend"] == "external_pangenome"
        and row["major_coverage"] == 15
        and row["minor_coverage"] == 5
    ]
    ceiling_called = sum(
        sum(locus["ceiling_called"] for locus in row["loci"])
        for row in external_positive
    )
    ceiling_possible = sum(len(row["loci"]) for row in external_positive)
    ceiling_power = ceiling_called / max(1, ceiling_possible)
    gates["coordinate_ceiling_power"] = {
        "value": ceiling_power,
        "threshold": 0.75,
        "pass": ceiling_power >= 0.75,
    }
    for frontend, retention_threshold in (
        ("external_pangenome", 0.90),
        ("reference_free_unitig", 0.80),
    ):
        subset = [row for row in rows if row["frontend"] == frontend]
        standard_positive = [
            row for row in subset if row["major_coverage"] == 15 and row["minor_coverage"] == 5
        ]
        stress_positive = [
            row for row in subset if row["major_coverage"] == 95 and row["minor_coverage"] == 5
        ]
        standard_negative = [
            row for row in subset if row["major_coverage"] == 20 and row["minor_coverage"] == 0
        ]
        stress_negative = [
            row for row in subset if row["major_coverage"] == 100 and row["minor_coverage"] == 0
        ]
        frontend_controls = [row for row in controls if row["frontend"] == frontend]
        retained = sum(row["ablations"][selected]["retained_loci"] for row in standard_positive)
        ceiling = sum(row["ablations"][selected]["ceiling_positive_loci"] for row in standard_positive)
        retention = retained / max(1, ceiling)
        gates[f"{frontend}_standard_retention"] = {
            "value": retention,
            "threshold": retention_threshold,
            "pass": retention >= retention_threshold,
        }
        for label, condition, threshold in (
            ("standard_positive_calls", standard_positive, 4),
            ("stress_positive_calls", stress_positive, 3),
        ):
            calls = sum(row["ablations"][selected]["sample_call"] for row in condition)
            gates[f"{frontend}_{label}"] = {
                "value": calls,
                "threshold": threshold,
                "pass": calls >= threshold,
            }
        negative_groups = {
            "standard_negative": standard_negative,
            "stress_negative": stress_negative,
            "paralog": [row for row in frontend_controls if row.get("mechanism_control") == "synthetic_paralog"],
            "clustered_error": [row for row in frontend_controls if row.get("mechanism_control") == "clustered_error"],
            "phase_permuted": [row for row in frontend_controls if row.get("mechanism_control") == "phase_permuted"],
        }
        all_negative = []
        for label, condition in negative_groups.items():
            calls = sum(row["ablations"][selected]["sample_call"] for row in condition)
            gates[f"{frontend}_{label}_calls"] = {
                "value": calls,
                "threshold": 0,
                "pass": bool(condition) and calls == 0,
            }
            all_negative.extend(condition)
        maximum_rate = max(
            (
                row["ablations"][selected]["branch_signatures_per_callable_mb"]
                for row in all_negative
            ),
            default=math.inf,
        )
        gates[f"{frontend}_negative_branches_per_mb"] = {
            "value": maximum_rate if math.isfinite(maximum_rate) else None,
            "threshold": 0.50,
            "pass": maximum_rate <= 0.50,
        }
        heterogeneous = [
            row for row in frontend_controls if row.get("mechanism_control") == "heterogeneous_abundance"
        ]
        abstentions = sum(row["ablations"][selected]["sample_abstain"] for row in heterogeneous)
        gates[f"{frontend}_heterogeneous_abstention"] = {
            "value": abstentions,
            "threshold": len(heterogeneous),
            "pass": bool(heterogeneous) and abstentions == len(heterogeneous),
        }
        called_positive = [
            row["ablations"][selected]
            for row in standard_positive + stress_positive
            if row["ablations"][selected]["sample_call"]
        ]
        errors = [row["absolute_fraction_error"] for row in called_positive if row["absolute_fraction_error"] is not None]
        cvs = [row["abundance_cv"] for row in called_positive if row["abundance_cv"] is not None]
        median_error = float(np.median(errors)) if errors else math.inf
        median_cv = float(np.median(cvs)) if cvs else math.inf
        gates[f"{frontend}_fraction_error"] = {
            "value": median_error if math.isfinite(median_error) else None,
            "threshold": 0.05,
            "pass": median_error <= 0.05,
        }
        gates[f"{frontend}_abundance_cv"] = {
            "value": median_cv if math.isfinite(median_cv) else None,
            "threshold": 0.30,
            "pass": median_cv <= 0.30,
        }
        peak = max(
            (row["peak_rss_gb"] for row in subset + frontend_controls), default=math.inf
        )
        gates[f"{frontend}_peak_rss_gb"] = {
            "value": peak if math.isfinite(peak) else None,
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


def run_cached_library(
    *,
    cache_path: Path,
    index,
    model,
    major,
    minor,
    windows,
    major_coverage,
    minor_coverage,
    error_rate,
    seed,
    library_id,
    pair_stream=None,
    localization_major=None,
):
    if cache_path.is_file():
        print(f"loading cache {cache_path}", flush=True)
        row = read_json_gz(cache_path)
        return add_path_localization(row, model, localization_major or major)
    print(f"starting {library_id} / {index.name}", flush=True)
    row = evaluate_one(
        index=index,
        model=model,
        major=major,
        minor=minor,
        windows=windows,
        major_coverage=major_coverage,
        minor_coverage=minor_coverage,
        error_rate=error_rate,
        seed=seed,
        library_id=library_id,
        pair_stream=pair_stream,
        localization_major=localization_major,
    )
    write_json_gz(cache_path, row)
    return row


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
    windows, audit = select_v5_windows(major, minor, args.seed)
    panel_path = args.outdir / "kmer_sphere_v5_panel.json"
    if not panel_path.is_file():
        write_panel(windows, audit, assemblies, panel_path, args.seed)
    else:
        existing = json.loads(panel_path.read_text())
        if existing["seed"] != args.seed:
            raise ValueError("Existing frozen v5 panel seed mismatch")
    print(f"frozen panel: {panel_path}", flush=True)
    if args.panel_only:
        return

    split = "development" if (args.quick or args.development_only) else "heldout"
    selected_windows = [window for window in windows if window.split == split]
    indexes = {
        "external_pangenome": build_external_index(major),
        "reference_free_unitig": build_training_unitig_index(
            major, coverage=TRAINING_COVERAGE, seed=args.seed + 101
        ),
    }
    models = build_or_load_marker_models(major, args.outdir, args.seed)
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
            raise FileNotFoundError(f"Held-out requires locked selection: {args.selection}")
        conditions = CONDITIONS
        replicates = HELDOUT_REPLICATES
        suffix = "heldout"

    cache_dir = args.outdir / f"kmer_sphere_v5_{suffix}_cache"
    cache_dir.mkdir(exist_ok=True)
    rows = []
    for condition_index, (name, major_cov, minor_cov, error_rate) in enumerate(conditions):
        for replicate in range(replicates):
            library_seed = (
                args.seed
                + (40_000 if split == "heldout" else 4_000)
                + condition_index * 100
                + replicate
            )
            library_id = f"{split}_{name}_r{replicate}"
            for frontend, index in indexes.items():
                cache_path = cache_dir / f"{library_id}_{frontend}.json.gz"
                row = run_cached_library(
                    cache_path=cache_path,
                    index=index,
                    model=models[frontend],
                    major=major,
                    minor=minor,
                    windows=selected_windows,
                    major_coverage=major_cov,
                    minor_coverage=minor_cov,
                    error_rate=error_rate,
                    seed=library_seed,
                    library_id=library_id,
                )
                rows.append(row)
                gc.collect()

    controls = []
    if not args.quick:
        control_seed = args.seed + (49_000 if split == "heldout" else 9_000)
        control_dir = args.outdir / f"kmer_sphere_v5_{suffix}_control_cache"
        control_dir.mkdir(exist_ok=True)
        augmented, paralog_audit = build_paralog_challenge_assembly(major, control_seed + 1)
        for frontend, index in indexes.items():
            control_specs = (
                (
                    "synthetic_paralog",
                    augmented,
                    20,
                    0,
                    0.002,
                    neutral_stream_library(augmented, minor, 20, 0, 0.002, control_seed + 2),
                ),
                (
                    "clustered_error",
                    major,
                    100,
                    0,
                    0.010,
                    clustered_error_stream(major, coverage=100, error_rate=0.010, seed=control_seed + 3),
                ),
                (
                    "heterogeneous_abundance",
                    major,
                    15,
                    5,
                    0.002,
                    heterogeneous_stream(major, minor, seed=control_seed + 4),
                ),
            )
            for control_name, control_major, major_cov, minor_cov, error_rate, stream in control_specs:
                library_id = f"{split}_{control_name}_r0"
                cache_path = control_dir / f"{library_id}_{frontend}.json.gz"
                row = run_cached_library(
                    cache_path=cache_path,
                    index=index,
                    model=models[frontend],
                    major=control_major,
                    minor=minor,
                    windows=[],
                    major_coverage=major_cov,
                    minor_coverage=minor_cov,
                    error_rate=error_rate,
                    seed=control_seed,
                    library_id=library_id,
                    pair_stream=stream,
                    localization_major=major,
                )
                row["mechanism_control"] = control_name
                if control_name == "synthetic_paralog":
                    row["control_audit"] = paralog_audit
                controls.append(row)
                gc.collect()
        standard_positive = [
            row
            for row in rows
            if row["major_coverage"] == 15
            and row["minor_coverage"] == 5
            and row["library_id"].endswith("_r0")
        ]
        for row in standard_positive:
            controls.append(permuted_control(row, control_seed + 5))

    candidate_path = args.outdir / f"kmer_sphere_v5_{suffix}_candidates.json.gz"
    write_json_gz(
        candidate_path,
        {
            "schema_version": 1,
            "experiment": "kmer_sphere_v5",
            "split": split,
            "libraries": rows,
            "mechanism_controls": controls,
        },
    )
    candidate_checksum = file_sha256(candidate_path)

    selection_payload = None
    gates = {"evaluated": False, "reason": "quick_has_no_selection"}
    if args.development_only:
        selected, summaries, advance = select_configuration(rows, controls)
        selection_payload = {
            "schema_version": 1,
            "experiment": "kmer_sphere_v5",
            "status": "locked_before_heldout",
            "seed": args.seed,
            "panel_sha256": file_sha256(panel_path),
            "development_candidates": str(candidate_path),
            "development_candidates_sha256": candidate_checksum,
            "selected_configuration": selected,
            "advance_to_heldout": advance,
            "thresholds": {
                "P": {"events": 2, "span_bp": 20, "fragments": 4},
                "G": "preregistered frontend-specific complete-context rule",
                "L_log10_lr": 6.0,
                "B": {"side_fragments": 4, "fraction_difference": 0.08, "mass_residual": 0.35},
                "shared_abundance_cv": 0.30,
            },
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
        if selection_payload["seed"] != args.seed:
            raise ValueError("Selection seed mismatch")
        if selection_payload["panel_sha256"] != file_sha256(panel_path):
            raise ValueError("Selection panel checksum mismatch")
        development_candidates = Path(selection_payload["development_candidates"])
        if file_sha256(development_candidates) != selection_payload["development_candidates_sha256"]:
            raise ValueError("Development candidate checksum mismatch")
        if not selection_payload["advance_to_heldout"]:
            raise ValueError("No feasible development configuration; held-out forbidden")
        selected = selection_payload["selected_configuration"]
        path_configuration_by_name(selected)
        gates = heldout_gates(rows, controls, selected)

    result = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v5",
        "status": "quick_development" if args.quick else split,
        "preregistration": PREREGISTRATION,
        "panel": str(panel_path),
        "panel_sha256": file_sha256(panel_path),
        "candidate_table": str(candidate_path),
        "candidate_table_sha256": candidate_checksum,
        "leakage_audit": {
            "algorithm_inputs": ["opaque fragment identifiers", "read sequences", "mate numbers"],
            "read_name_source_leakage": False,
            "minor_reference_used": False,
            "truth_fields_evaluation_only": True,
        },
        "parameters": {
            "seed": args.seed,
            "conditions": [
                {"name": name, "major_coverage": major_cov, "minor_coverage": minor_cov, "error_rate": error}
                for name, major_cov, minor_cov, error in conditions
            ],
            "replicates": replicates,
            "factorial_configurations": [asdict(config) | {"name": config.name} for config in PATH_CONFIGS],
        },
        "libraries": [compact_library(row) for row in rows],
        "mechanism_controls": [compact_library(row) for row in controls],
        "selection": selection_payload,
        "gates": gates,
        "peak_rss_gb": max([peak_rss_gb()] + [row["peak_rss_gb"] for row in rows + controls]),
    }
    result_path = args.outdir / f"kmer_sphere_v5_{suffix}.json"
    result_path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"wrote {candidate_path} ({candidate_checksum})", flush=True)
    print(f"wrote {result_path}", flush=True)
    if selection_payload is not None and args.development_only:
        print(
            f"locked selection: {selection_payload['selected_configuration']}; "
            f"advance={selection_payload['advance_to_heldout']}",
            flush=True,
        )


if __name__ == "__main__":
    main()
