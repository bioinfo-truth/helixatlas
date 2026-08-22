"""Freeze and run the V21r matched-seed, caller-independent E0 audit."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import resource
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import kmer_sphere_v21f3_pair_constraints as f3
import kmer_sphere_v21q_genome_disjoint_qualification as v21q
from helixatlas_path import (
    SphereEvidenceConfig,
    PairObservation,
    build_pair_independent_e0,
    build_resolution_equivalence,
    observability,
    resolution_accepts_sequence,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _load_panel, _truth
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/118"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21r-matched-seed-e0-observability-preregistration.md"
)
CONTRACT = Path("results/kmer_sphere_v21r_matched_seed_e0_observability_contract.json")
RESULT = Path("results/kmer_sphere_v21r_matched_seed_e0_observability.json")
SOURCE = v21q.SOURCE_CONTRACT
AUDIT_SEED = 2026082101
TECHNICAL_SEEDS = (2026082001, *range(2026082101, 2026082124))
GEOMETRIES = ("gapped_narrow", "gapped_wide")


def _stable_seed(*values: object) -> int:
    encoded = ":".join(map(str, values)).encode()
    return int.from_bytes(hashlib.sha256(encoded).digest()[:8], "big")


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _phred_character(error_rate: float) -> str:
    score = int(np.clip(round(-10.0 * math.log10(error_rate)), 0, 40))
    return chr(score + 33)


def _latent_fragments(
    sequence: str,
    coverage: float,
    error_rate: float,
    read_length: int,
    rng: np.random.Generator,
    prefix: str,
) -> list[dict]:
    """Freeze common random numbers before applying an insert geometry."""
    count = int(rng.poisson(coverage * len(sequence) / (2 * read_length)))
    rows = []
    for index in range(count):
        rows.append(
            {
                "prefix": prefix,
                "index": index,
                "sequence": sequence,
                "insert_z": float(rng.normal()),
                "start_quantile": float(rng.random()),
                "r1_error_mask": rng.random(read_length) < error_rate,
                "r2_error_mask": rng.random(read_length) < error_rate,
                "r1_error_choice": rng.integers(0, 3, size=read_length),
                "r2_error_choice": rng.integers(0, 3, size=read_length),
            }
        )
    return rows


def _apply_errors(
    sequence: str, mask: np.ndarray, choices: np.ndarray
) -> str:
    bases = list(sequence)
    for index in np.flatnonzero(mask):
        alternatives = [base for base in "ACGT" if base != bases[int(index)]]
        bases[int(index)] = alternatives[int(choices[int(index)])]
    return "".join(bases)


def _materialize_latent_pair(
    latent: dict,
    geometry: dict,
    error_rate: float,
    read_length: int,
) -> PairObservation:
    sequence = latent["sequence"]
    realized = int(
        np.clip(
            round(geometry["insert_mean"] + geometry["insert_sd"] * latent["insert_z"]),
            read_length,
            len(sequence),
        )
    )
    possible_starts = len(sequence) - realized + 1
    start = min(
        possible_starts - 1,
        int(latent["start_quantile"] * possible_starts),
    )
    fragment = sequence[start : start + realized]
    r1 = _apply_errors(
        fragment[:read_length], latent["r1_error_mask"], latent["r1_error_choice"]
    )
    r2 = _apply_errors(
        reverse_complement(fragment[-read_length:]),
        latent["r2_error_mask"],
        latent["r2_error_choice"],
    )
    quality = _phred_character(error_rate) * read_length
    return PairObservation(
        f'{latent["prefix"]}:{latent["index"]}', r1, r2, quality, quality
    )


def _generator_parameters() -> dict:
    prior = json.loads(f3.CONTRACT.read_text())
    factors = prior["strata"]["long_pair_geometry_identifiable"]
    geometries = {
        row["geometry"]: row
        for row in factors["library_geometries"]
        if row["geometry"] in GEOMETRIES
    }
    if set(geometries) != set(GEOMETRIES):
        raise RuntimeError("V21r geometry contract drift")
    return {
        "dominant_depth": factors["dominant_depth"],
        "alternate_depth": factors["alternate_depth"],
        "error_rate": factors["error_rate"],
        "read_length": factors["read_length"],
        "geometries": [geometries[name] for name in GEOMETRIES],
    }


def prepare_contract() -> dict:
    source = json.loads(SOURCE.read_text())
    qualification = json.loads(v21q.RESULT.read_text())
    if not qualification["qualification_panel_opened"] or qualification["passed"]:
        raise RuntimeError("V21q revealed-development boundary drift")
    parameters = _generator_parameters()
    expected_cells = (
        sum(len(genome["loci"]) for genome in source["panel"])
        * len(TECHNICAL_SEEDS)
        * len(GEOMETRIES)
    )
    payload = {
        "schema_version": 1,
        "experiment": "v21r_matched_seed_e0_observability_audit",
        "issue": ISSUE,
        "status": "frozen_before_e0_outcomes",
        "inference_class": "revealed_development_sampling_audit_not_qualification",
        "outcome_visibility": {
            "v21q_qualification_seen": True,
            "v21r_e0_outcomes_seen": False,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": False,
        },
        "experimental_unit": "source genome",
        "nesting": "locus/context, geometry, and technical seed are nested repeated measurements within genome",
        "paired_block": "source genome, locus, and technical seed",
        "technical_seeds": list(TECHNICAL_SEEDS),
        "audit_seed": AUDIT_SEED,
        "common_random_numbers": {
            "random_stream_key": "audit seed, accession, locus, sample type, technical seed",
            "geometry_excluded_from_random_stream": True,
            "shared_draws": [
                "fragment count",
                "insert normal variates",
                "start quantiles",
                "sequencing error draws",
                "fragment shuffle",
            ],
        },
        "source_accessions": [row["accession"] for row in source["panel"]],
        "contexts": list(v21q.CONTEXTS),
        "geometries": list(GEOMETRIES),
        "sample_type": "two_strain",
        "expected_cells": expected_cells,
        "simulation": parameters,
        "path_carrier": json.loads(v21q.CONTRACT.read_text())["path_carrier"],
        "reference": {
            "v21q_seed": 2026082001,
            "v21q_narrow_e0_observable_cells": 9,
            "v21q_wide_e0_observable_cells": 16,
            "cells_per_seed_geometry": 18,
            "exact_replay_claimed": False,
        },
        "decision_thresholds": {
            "systematic_narrow_deficit_points": -0.10,
            "maximum_one_sided_genome_sign_flip_p": 0.05,
        },
        "gates": {
            "maximum_resource_unresolved_cells": 0,
            "maximum_stored_state_count": 200_000,
            "maximum_cell_runtime_seconds": 10.0,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifact_sha256": {
            "kmer_sphere_v21r_matched_seed_e0_observability.py": sha256(
                Path("kmer_sphere_v21r_matched_seed_e0_observability.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(SOURCE): sha256(SOURCE),
            str(v21q.CONTRACT): sha256(v21q.CONTRACT),
            str(v21q.RESULT): sha256(v21q.RESULT),
            str(f3.CONTRACT): sha256(f3.CONTRACT),
            "helixatlas_path/sphere_evidence.py": sha256(
                Path("helixatlas_path/sphere_evidence.py")
            ),
            "helixatlas_path/resolution_equivalence.py": sha256(
                Path("helixatlas_path/resolution_equivalence.py")
            ),
        },
        "stopping_rule": (
            "run once and publish all gates and seed distributions without seed "
            "selection, E0 repair, parameter change, or qualification reinterpretation"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _matched_cells(contract: dict) -> tuple[list[dict], dict, dict, dict]:
    source = json.loads(SOURCE.read_text())
    panel, sequences = _load_panel(source)
    lookup = {
        (genome["accession"], locus["locus_id"]): (genome, locus)
        for genome in panel
        for locus in genome["loci"]
    }
    geometries = {
        row["geometry"]: row for row in contract["simulation"]["geometries"]
    }
    scheduled_blocks = [
        (genome, locus, technical_seed)
        for genome in panel
        for locus in genome["loci"]
        for technical_seed in contract["technical_seeds"]
    ]
    cells_by_id = {}
    for genome, locus, technical_seed in scheduled_blocks:
        local, alternate, _ = _truth(genome, locus, sequences, source)
        cell_rng = np.random.default_rng(
            _stable_seed(
                contract["audit_seed"],
                genome["accession"],
                locus["locus_id"],
                contract["sample_type"],
                technical_seed,
            )
        )
        simulation = contract["simulation"]
        major = _latent_fragments(
            local,
            simulation["dominant_depth"],
            simulation["error_rate"],
            read_length=simulation["read_length"],
            rng=cell_rng,
            prefix="major",
        )
        minor = _latent_fragments(
            alternate,
            simulation["alternate_depth"],
            simulation["error_rate"],
            read_length=simulation["read_length"],
            rng=cell_rng,
            prefix="alternate",
        )
        latent = major + minor
        order = cell_rng.permutation(len(latent))
        for geometry_name in contract["geometries"]:
            geometry = geometries[geometry_name]
            cell_id = ":".join(
                (
                    genome["accession"],
                    locus["locus_id"],
                    geometry_name,
                    str(technical_seed),
                )
            )
            cells_by_id[cell_id] = {
                "cell_id": ":".join(
                    (
                        genome["accession"],
                        locus["locus_id"],
                        geometry_name,
                        str(technical_seed),
                    )
                ),
                "accession": genome["accession"],
                "locus_id": locus["locus_id"],
                "context": locus["context"],
                "geometry": geometry_name,
                "technical_seed": technical_seed,
                "pairs": [
                    _materialize_latent_pair(
                        latent[int(index)],
                        geometry,
                        simulation["error_rate"],
                        simulation["read_length"],
                    )
                    for index in order
                ],
            }
    run_rng = np.random.default_rng(
        _stable_seed(contract["audit_seed"], "run-order")
    )
    scheduled_ids = sorted(cells_by_id)
    cells = [
        cells_by_id[scheduled_ids[int(index)]]
        for index in run_rng.permutation(len(scheduled_ids))
    ]
    return cells, source, sequences, lookup


def _absence_reason(evidence, equivalence, raw: dict, accepted: bool) -> str | None:
    if accepted:
        return None
    if not equivalence.start_nodes:
        return "missing_path_start_anchor"
    if not equivalence.accept_nodes:
        return "missing_path_exit_anchor"
    if not evidence.factors:
        return "no_replicated_specific_factor"
    if not any(row.compatible for row in equivalence.factor_classes):
        return "no_compatible_factor"
    if not raw["all_truth_edges_observed"]:
        return "incomplete_truth_edge_observation"
    return "resolution_language_mismatch"


def _row(cell: dict, contract: dict, source: dict, sequences: dict, lookup: dict) -> dict:
    genome, locus = lookup[(cell["accession"], cell["locus_id"])]
    local, alternate, _ = _truth(genome, locus, sequences, source)
    config = SphereEvidenceConfig(**contract["path_carrier"])
    truth = alternate[config.path_start : config.path_end]
    started = time.perf_counter()
    evidence = build_pair_independent_e0(cell["pairs"], local, config)
    equivalence, audit = build_resolution_equivalence(evidence, local, config)
    elapsed = time.perf_counter() - started
    accepted = resolution_accepts_sequence(equivalence, truth)
    raw = observability(cell["pairs"], truth, config.kmer)
    resource_unresolved = (
        evidence.audit["union"]["status"] == "resource_unresolved"
        or any(row.resource_unresolved for row in equivalence.factor_classes)
    )
    return {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "locus_id": cell["locus_id"],
        "context": cell["context"],
        "geometry": cell["geometry"],
        "technical_seed": cell["technical_seed"],
        "pair_count": len(cell["pairs"]),
        "truth_edges": raw["truth_edges"],
        "observed_truth_edges": raw["observed_truth_edges"],
        "truth_edge_observable_fraction": raw["truth_edge_observable_fraction"],
        "all_truth_edges_observed": raw["all_truth_edges_observed"],
        "e0_truth_accepted": accepted,
        "absence_reason": _absence_reason(evidence, equivalence, raw, accepted),
        "start_node_count": len(equivalence.start_nodes),
        "accept_node_count": len(equivalence.accept_nodes),
        "replicated_specific_edge_count": len(evidence.replicated_specific_edges),
        "factor_count": len(evidence.factors),
        "compatible_factor_count": sum(
            row.compatible for row in equivalence.factor_classes
        ),
        "lifted_walk_count": len(equivalence.lifted_walks),
        "stored_state_count": equivalence.stored_state_count,
        "visited_local_filter_states": audit["visited_local_filter_states"],
        "resource_unresolved": resource_unresolved,
        "elapsed_seconds": elapsed,
    }


def _macro_rate(rows: list[dict], field: str) -> float:
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["accession"]].append(bool(row[field]))
    return float(
        np.mean([sum(values) / len(values) for values in grouped.values()])
    )


def _stratum_rates(rows: list[dict], key: str) -> dict:
    output = {}
    for value in sorted({row[key] for row in rows}):
        selected = [row for row in rows if row[key] == value]
        output[str(value)] = {
            "cells": len(selected),
            "e0_truth_observable_rate": sum(
                row["e0_truth_accepted"] for row in selected
            )
            / len(selected),
            "mean_truth_edge_observable_fraction": float(
                np.mean([row["truth_edge_observable_fraction"] for row in selected])
            ),
        }
    return output


def _geometry_summary(rows: list[dict], geometry: str) -> dict:
    selected = [row for row in rows if row["geometry"] == geometry]
    per_seed_counts = {
        str(seed): sum(
            row["e0_truth_accepted"]
            for row in selected
            if row["technical_seed"] == seed
        )
        for seed in sorted({row["technical_seed"] for row in selected})
    }
    counts = list(per_seed_counts.values())
    return {
        "cells": len(selected),
        "pooled_e0_truth_observable_rate": sum(
            row["e0_truth_accepted"] for row in selected
        )
        / len(selected),
        "genome_macro_e0_truth_observable_rate": _macro_rate(
            selected, "e0_truth_accepted"
        ),
        "mean_truth_edge_observable_fraction": float(
            np.mean([row["truth_edge_observable_fraction"] for row in selected])
        ),
        "per_seed_observable_cells": per_seed_counts,
        "per_seed_observable_cell_range": [min(counts), max(counts)],
        "per_seed_observable_cell_quantiles": {
            "q025": float(np.quantile(counts, 0.025)),
            "median": float(np.median(counts)),
            "q975": float(np.quantile(counts, 0.975)),
        },
        "by_genome": _stratum_rates(selected, "accession"),
        "by_context": _stratum_rates(selected, "context"),
        "by_locus": _stratum_rates(selected, "locus_id"),
        "absence_reason_counts": dict(
            sorted(
                Counter(
                    row["absence_reason"]
                    for row in selected
                    if row["absence_reason"] is not None
                ).items()
            )
        ),
    }


def _geometry_test(rows: list[dict]) -> dict:
    grouped = defaultdict(lambda: defaultdict(list))
    for row in rows:
        grouped[row["accession"]][row["geometry"]].append(
            float(row["e0_truth_accepted"])
        )
    differences = {
        accession: float(
            np.mean(values["gapped_narrow"])
            - np.mean(values["gapped_wide"])
        )
        for accession, values in sorted(grouped.items())
    }
    observed = float(np.mean(list(differences.values())))
    values = list(differences.values())
    permutations = [
        float(np.mean([sign * value for sign, value in zip(signs, values, strict=True)]))
        for signs in itertools.product((-1.0, 1.0), repeat=len(values))
    ]
    return {
        "genome_narrow_minus_wide": differences,
        "observed_genome_macro_narrow_minus_wide": observed,
        "one_sided_exact_sign_flip_p_for_narrow_deficit": sum(
            value <= observed + 1e-12 for value in permutations
        )
        / len(permutations),
        "permutation_count": len(permutations),
        "independent_units": len(values),
    }


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"source drift: {name}")
    cells, source, sequences, lookup = _matched_cells(contract)
    rows = []
    for index, cell in enumerate(cells, 1):
        rows.append(_row(cell, contract, source, sequences, lookup))
        if index % 24 == 0 or index == len(cells):
            print(f"V21r E0 cell {index}/{len(cells)}", flush=True)

    block_pair_counts = defaultdict(dict)
    for row in rows:
        key = (row["accession"], row["locus_id"], row["technical_seed"])
        block_pair_counts[key][row["geometry"]] = row["pair_count"]
    pair_counts_matched = all(
        set(values) == set(GEOMETRIES)
        and values["gapped_narrow"] == values["gapped_wide"]
        for values in block_pair_counts.values()
    )
    narrow = _geometry_summary(rows, "gapped_narrow")
    wide = _geometry_summary(rows, "gapped_wide")
    geometry_test = _geometry_test(rows)
    thresholds = contract["decision_thresholds"]
    systematic_deficit = (
        geometry_test["observed_genome_macro_narrow_minus_wide"]
        <= thresholds["systematic_narrow_deficit_points"]
        and geometry_test["one_sided_exact_sign_flip_p_for_narrow_deficit"]
        <= thresholds["maximum_one_sided_genome_sign_flip_p"]
    )
    gates = contract["gates"]
    summary = {
        "cells": len(rows),
        "independent_genomes": len({row["accession"] for row in rows}),
        "nested_loci": len({row["locus_id"] for row in rows}),
        "technical_seeds": len({row["technical_seed"] for row in rows}),
        "narrow": narrow,
        "wide": wide,
        "geometry_test": geometry_test,
        "systematic_narrow_geometry_deficit": systematic_deficit,
        "maximum_stored_state_count": max(row["stored_state_count"] for row in rows),
        "maximum_cell_runtime_seconds": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
        "resource_unresolved_cells": sum(row["resource_unresolved"] for row in rows),
        "v21q_reference_within_empirical_seed_range": {
            "narrow": narrow["per_seed_observable_cell_range"][0]
            <= contract["reference"]["v21q_narrow_e0_observable_cells"]
            <= narrow["per_seed_observable_cell_range"][1],
            "wide": wide["per_seed_observable_cell_range"][0]
            <= contract["reference"]["v21q_wide_e0_observable_cells"]
            <= wide["per_seed_observable_cell_range"][1],
        },
    }
    checks = {
        "exact_schedule": len(rows) == contract["expected_cells"]
        and len(block_pair_counts) * len(GEOMETRIES) == len(rows),
        "exact_source_accessions": {row["accession"] for row in rows}
        == set(contract["source_accessions"]),
        "exact_contexts": {row["context"] for row in rows}
        == set(contract["contexts"]),
        "exact_seed_schedule": {row["technical_seed"] for row in rows}
        == set(contract["technical_seeds"]),
        "matched_pair_counts": pair_counts_matched,
        "zero_resource_unresolved": summary["resource_unresolved_cells"]
        <= gates["maximum_resource_unresolved_cells"],
        "stored_state_bound": summary["maximum_stored_state_count"]
        <= gates["maximum_stored_state_count"],
        "cell_runtime_bound": summary["maximum_cell_runtime_seconds"]
        <= gates["maximum_cell_runtime_seconds"],
        "peak_rss_bound": summary["peak_rss_gib"]
        <= gates["maximum_peak_rss_gib"],
        "caller_stages_excluded": True,
    }
    payload = {
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "contract_sha256": sha256(CONTRACT),
        "status": "matched_seed_e0_observability_audit_complete",
        "inference_class": contract["inference_class"],
        "v21q_reinterpreted": False,
        "qualification_claimed": False,
        "checks": checks,
        "summary": summary,
        "rows": rows,
        "passed": all(checks.values()),
    }
    payload["decision"] = (
        "stop_for_integrity_or_resource_review"
        if not payload["passed"]
        else "systematic_narrow_geometry_deficit_requires_review"
        if systematic_deficit
        else "sampling_variability_dominant_authorize_repeat_equivalence_study"
    )
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    payload = prepare_contract() if args.prepare_contract else run()
    if not args.prepare_contract:
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
