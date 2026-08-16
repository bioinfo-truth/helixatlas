"""Freeze and run the V21f4a2 sphere-branch path decomposition audit."""

from __future__ import annotations

import argparse
import json
import resource
from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np

from helixatlas_path import (
    build_fragment_pathlet_embedding,
    build_sphere_pathlet_graph,
    factor_candidate_similarity,
    factor_path_continuity,
    factorize_sphere_paths,
    project_sphere_branch_neighborhood,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f3_pair_constraints import _long_cells
from kmer_sphere_v21f4a_pathlet_embedding import (
    SEED,
    TECHNICAL_SEED,
    _balanced_accuracy,
    _label,
    _source_paths,
    _tokens,
)
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4a2-sphere-path-decomposition-preregistration.md")
V21B_CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21F3_CONTRACT = Path("results/kmer_sphere_v21f3_pair_constraint_contract.json")
V21F4A_CONTRACT = Path("results/kmer_sphere_v21f4a_pathlet_embedding_contract.json")
V21F4A_DEVELOPMENT = Path("results/kmer_sphere_v21f4a_pathlet_embedding_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4a2_sphere_path_decomposition_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4a2_sphere_path_decomposition_development.json")
CONTRACT_SHA256 = "46b876e6152a06997352d540f05578951965149ebacb1574da380229a796abc3"
RADII = (5, 10, 20, 40)
GRAPH_WEIGHTS = (0.0, 0.1, 1.0)
V21F4A_ACCURACY = 0.6517382454051988


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def prepare_contract() -> dict:
    source = json.loads(V21B_CONTRACT.read_text())
    expected = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21F3_CONTRACT: "5e8bf4701475a56aad89b3e999a040a5918272061d468d7b0f9e9fcc918439df",
        V21F4A_CONTRACT: "964d056a21b75702f27699ba5c7bee9c7850cbe308e5dc6b5e61503b4bbbfafd",
        V21F4A_DEVELOPMENT: "d86436de44e72ff3e4f428550dd4ea6aa230732c32ba5ed75241f4af40bb4bcb",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4a2_sphere_path_decomposition",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "experimental_unit": "source genome; loci and fragment geometries are nested",
        "authorized_development_accessions": [
            row["accession"] for row in source["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in source["panel"] if row["split"] == "reserved_heldout"
        ],
        "fixed_embedding": {
            "pathlet_bases": 41,
            "minimum_fragment_support": 2,
            "maximum_fragment_fraction": 1.0,
            "stride": 1,
            "components": 2,
            "maximum_iterations": 300,
        },
        "grid": {"branch_radius": list(RADII), "graph_weight": list(GRAPH_WEIGHTS)},
        "branch_seed": "directed in-degree >1 or out-degree >1",
        "fit_excludes": [
            "source_label",
            "candidate_path",
            "truth_sequence",
            "genome_coordinate",
            "fragment_start",
            "realized_insert",
        ],
        "eligibility": {
            "minimum_informative_fragments_per_source": 4,
            "correct_and_broken_must_both_be_eligible": True,
        },
        "selection_order": [
            "require all six genomes and at least 18 matched eligible cells",
            "maximize genome-macro correct-minus-broken balanced accuracy",
            "maximize correct-link genome-macro balanced accuracy",
            "maximize distinct-factor decoding",
            "prefer smaller radius and lower graph weight",
        ],
        "gates": {
            "minimum_eligible_genomes": 6,
            "minimum_eligible_cells": 18,
            "minimum_correct_accuracy": 0.75,
            "minimum_pairing_gain": 0.05,
            "minimum_distinct_factor_decoding": 0.75,
            "minimum_accuracy_gain_over_v21f4a": 0.05,
            "v21f4a_locked_accuracy": V21F4A_ACCURACY,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "no_target_interpretation": "branch incidence and factor balance are descriptive, never a strain call",
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F4A_CONTRACT): sha256(V21F4A_CONTRACT),
            str(V21F4A_DEVELOPMENT): sha256(V21F4A_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _evaluate(cell: dict, pairs: list, paths: tuple[str, str], config: dict) -> dict:
    embedding = build_fragment_pathlet_embedding(
        pairs,
        pathlet_bases=41,
        minimum_fragment_support=2,
        maximum_fragment_fraction=1.0,
    )
    full_graph = build_sphere_pathlet_graph(embedding)
    projection = project_sphere_branch_neighborhood(
        embedding, full_graph, radius=config["branch_radius"]
    )
    basic = {
        "fragments": len(embedding.fragment_ids),
        "full_pathlets": len(embedding.vocabulary),
        "full_shift_edges": full_graph.edges,
        "branch_seeds": len(projection.original_branch_columns),
        "projected_pathlets": len(projection.embedding.vocabulary),
        "projected_shift_edges": projection.graph.edges,
        "projected_nonzero": int(projection.embedding.matrix.nnz),
    }
    if min(projection.embedding.matrix.shape, default=0) < 2 or projection.embedding.matrix.nnz == 0:
        return {**basic, "eligible": False, "reason": "no_factorizable_branch_projection"}
    factors = factorize_sphere_paths(
        projection.embedding,
        projection.graph,
        components=2,
        graph_weight=config["graph_weight"],
        seed=SEED,
        maximum_iterations=300,
    )
    mass = np.sum(factors.fragment_membership, axis=0)
    continuity = factor_path_continuity(factors, projection.graph, top_fraction=0.20)
    factor_diagnostics = {
        "minor_factor_mass_fraction": float(np.min(mass) / max(np.sum(mass), 1e-12)),
        "reconstruction_error": factors.reconstruction_error,
        "graph_smoothness": factors.graph_smoothness,
        "objective": factors.objective,
        "iterations": factors.iterations,
        "converged": factors.converged,
        "mean_largest_component_fraction": float(
            np.mean([row["largest_component_fraction"] for row in continuity])
        ),
    }
    if cell["sample_type"] == "no_target":
        return {
            **basic,
            **factor_diagnostics,
            "eligible": False,
            "reason": "no_target_descriptive_only",
        }

    major_path, alternate_path = paths
    vocabulary = set(projection.embedding.vocabulary)
    major_unique = (_tokens(major_path, 41) - _tokens(alternate_path, 41)) & vocabulary
    alternate_unique = (_tokens(alternate_path, 41) - _tokens(major_path, 41)) & vocabulary
    pair_by_id = {pair.pair_id: pair for pair in pairs}
    row_indices = []
    labels = []
    for row_index, fragment_id in enumerate(projection.embedding.fragment_ids):
        pair = pair_by_id[fragment_id]
        observed = _tokens(pair.r1, 41) | _tokens(reverse_complement(pair.r2), 41)
        if observed & (major_unique | alternate_unique):
            row_indices.append(row_index)
            labels.append(_label(fragment_id))
    label_array = np.asarray(labels, dtype=np.int64)
    source_counts = [int(np.sum(label_array == value)) for value in (0, 1)]
    if min(source_counts, default=0) < 4:
        return {
            **basic,
            **factor_diagnostics,
            "eligible": False,
            "reason": "insufficient_source_informative_fragments",
            "informative_source_counts": source_counts,
        }
    assignments = np.argmax(factors.fragment_membership[row_indices], axis=1)
    major_similarity = factor_candidate_similarity(major_path, projection.embedding, factors)
    alternate_similarity = factor_candidate_similarity(alternate_path, projection.embedding, factors)
    return {
        **basic,
        **factor_diagnostics,
        "eligible": True,
        "informative_source_counts": source_counts,
        "balanced_source_accuracy": _balanced_accuracy(label_array, assignments),
        "distinct_factor_decoding": bool(
            np.argmax(major_similarity) != np.argmax(alternate_similarity)
        ),
        "major_factor_similarity": [float(value) for value in major_similarity],
        "alternate_factor_similarity": [float(value) for value in alternate_similarity],
    }


def _run_config(cells: list[dict], paths: dict, config: dict) -> list[dict]:
    rows = []
    for cell in cells:
        source_paths = paths[(cell["accession"], cell["locus_id"])]
        for arm, pairs in (("correct", cell["pairs"]), ("broken", _broken_links(cell["pairs"]))):
            rows.append(
                {
                    "config_id": config["config_id"],
                    "cell_id": cell["cell_id"],
                    "accession": cell["accession"],
                    "locus_id": cell["locus_id"],
                    "context": cell["context"],
                    "geometry": cell["geometry"],
                    "sample_type": cell["sample_type"],
                    "arm": arm,
                    **_evaluate(cell, pairs, source_paths, config),
                }
            )
    return rows


def _macro(rows: list[dict], key: str) -> float:
    by_genome = defaultdict(list)
    for row in rows:
        by_genome[row["accession"]].append(float(row[key]))
    return float(np.mean([np.mean(values) for values in by_genome.values()])) if by_genome else 0.0


def _summarize(rows: list[dict], config: dict) -> dict:
    positive = [row for row in rows if row["sample_type"] == "two_strain"]
    indexed = {(row["cell_id"], row["arm"]): row for row in positive}
    cell_ids = sorted({row["cell_id"] for row in positive})
    matched = [
        cell_id
        for cell_id in cell_ids
        if indexed[(cell_id, "correct")]["eligible"] and indexed[(cell_id, "broken")]["eligible"]
    ]
    correct = [indexed[(cell_id, "correct")] for cell_id in matched]
    broken = [indexed[(cell_id, "broken")] for cell_id in matched]
    correct_accuracy = _macro(correct, "balanced_source_accuracy")
    broken_accuracy = _macro(broken, "balanced_source_accuracy")
    no_target_correct = [
        row for row in rows if row["sample_type"] == "no_target" and row["arm"] == "correct"
    ]
    no_target_factored = [row for row in no_target_correct if "minor_factor_mass_fraction" in row]
    return {
        "config": config,
        "matched_eligible_cells": len(matched),
        "eligible_genomes": len({row["accession"] for row in correct}),
        "correct_balanced_accuracy": correct_accuracy,
        "broken_balanced_accuracy": broken_accuracy,
        "paired_difference": correct_accuracy - broken_accuracy,
        "distinct_factor_decoding_rate": _macro(correct, "distinct_factor_decoding"),
        "accuracy_gain_over_v21f4a": correct_accuracy - V21F4A_ACCURACY,
        "no_target_cells_with_branch_seeds": sum(row["branch_seeds"] > 0 for row in no_target_correct),
        "no_target_factorizable_cells": len(no_target_factored),
        "no_target_mean_minor_factor_mass_fraction": (
            float(np.mean([row["minor_factor_mass_fraction"] for row in no_target_factored]))
            if no_target_factored
            else None
        ),
    }


def _selection_key(summary: dict, contract: dict) -> tuple:
    config = summary["config"]
    eligible = (
        summary["eligible_genomes"] >= contract["gates"]["minimum_eligible_genomes"]
        and summary["matched_eligible_cells"] >= contract["gates"]["minimum_eligible_cells"]
    )
    return (
        int(eligible),
        summary["paired_difference"],
        summary["correct_balanced_accuracy"],
        summary["distinct_factor_decoding_rate"],
        -config["branch_radius"],
        -config["graph_weight"],
    )


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4a2 contract changed")
    contract = json.loads(CONTRACT.read_text())
    source = json.loads(V21B_CONTRACT.read_text())
    v21f3 = json.loads(V21F3_CONTRACT.read_text())
    cells = [cell for cell in _long_cells(v21f3, source) if cell["technical_seed"] == TECHNICAL_SEED]
    paths = _source_paths(source)
    configs = [
        {
            "config_id": f"branch_r{radius}_g{weight:.1f}",
            "branch_radius": radius,
            "graph_weight": weight,
        }
        for radius, weight in product(RADII, GRAPH_WEIGHTS)
    ]
    all_rows = []
    summaries = []
    for config in configs:
        rows = _run_config(cells, paths, config)
        all_rows.extend(rows)
        summaries.append(_summarize(rows, config))
    selected = max(summaries, key=lambda row: _selection_key(row, contract))
    selected_rows = [row for row in all_rows if row["config_id"] == selected["config"]["config_id"]]
    repeated = _run_config(cells, paths, selected["config"])
    deterministic = json.dumps(selected_rows, sort_keys=True) == json.dumps(repeated, sort_keys=True)
    peak = _peak_rss_gib()
    gates = {
        "eligible_panel": (
            selected["eligible_genomes"] >= contract["gates"]["minimum_eligible_genomes"]
            and selected["matched_eligible_cells"] >= contract["gates"]["minimum_eligible_cells"]
        ),
        "correct_accuracy": selected["correct_balanced_accuracy"] >= contract["gates"]["minimum_correct_accuracy"],
        "pairing_gain": selected["paired_difference"] >= contract["gates"]["minimum_pairing_gain"],
        "distinct_factor_decoding": (
            selected["distinct_factor_decoding_rate"]
            >= contract["gates"]["minimum_distinct_factor_decoding"]
        ),
        "gain_over_v21f4a": (
            selected["accuracy_gain_over_v21f4a"]
            >= contract["gates"]["minimum_accuracy_gain_over_v21f4a"]
        ),
        "deterministic": deterministic,
        "memory": peak < contract["gates"]["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": CONTRACT_SHA256,
        "development_only": True,
        "reserved_heldout_opened": False,
        "rows": all_rows,
        "summaries": summaries,
        "selected": selected,
        "gates": gates,
        "passed": all(gates.values()),
        "peak_rss_gib": peak,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--development", action="store_true")
    arguments = parser.parse_args()
    if arguments.prepare_contract == arguments.development:
        parser.error("choose exactly one action")
    if arguments.prepare_contract:
        prepare_contract()
    else:
        run_development()


if __name__ == "__main__":
    main()
