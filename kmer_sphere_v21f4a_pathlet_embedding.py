"""Freeze and run the V21f4a decodable fragment-by-pathlet screen."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np

from helixatlas_path import (
    build_fragment_pathlet_embedding,
    candidate_fragment_similarity,
    factor_candidate_similarity,
    factorize_fragment_pathlets,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _load_panel, _truth
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f3_pair_constraints import LONG_END, LONG_START, _long_cells
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4a-pathlet-embedding-preregistration.md")
V21B_CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21F3_CONTRACT = Path("results/kmer_sphere_v21f3_pair_constraint_contract.json")
V21F3_DEVELOPMENT = Path("results/kmer_sphere_v21f3_pair_constraint_development.json")
V21F3_AUDIT = Path("docs/kmer-sphere-v21f3-positive-attribution-audit.md")
CONTRACT = Path("results/kmer_sphere_v21f4a_pathlet_embedding_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4a_pathlet_embedding_development.json")
CONTRACT_SHA256 = "964d056a21b75702f27699ba5c7bee9c7850cbe308e5dc6b5e61503b4bbbfafd"
SEED = 2026081605
TECHNICAL_SEED = 2026081505
PATHLET_BASES = (31, 41, 61)
MINIMUM_SUPPORT = (2, 3)
MAXIMUM_FRACTION = (0.50, 0.75, 0.90)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    expected = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21F3_CONTRACT: "5e8bf4701475a56aad89b3e999a040a5918272061d468d7b0f9e9fcc918439df",
        V21F3_DEVELOPMENT: "72ed056ad25684aae665c665d5bd2b41c309c345cacbb5b9119dcc983e98864c",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4a_pathlet_embedding",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "experimental_unit": "source genome; loci and fragment geometries are nested",
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "cells": {
            "source": "V21f3 long-path simulator",
            "contexts": ["substitution", "tandem_repeat", "donor_segment"],
            "geometries": ["abutting", "gapped_narrow", "gapped_wide"],
            "sample_types": ["two_strain", "no_target"],
            "positive_cells": 54,
            "no_target_cells": 54,
        },
        "grid": {
            "pathlet_bases": list(PATHLET_BASES),
            "minimum_fragment_support": list(MINIMUM_SUPPORT),
            "maximum_fragment_fraction": list(MAXIMUM_FRACTION),
            "stride": 1,
            "components": 2,
            "maximum_iterations": 500,
        },
        "embedding": {
            "row": "one unique paired fragment",
            "features": "union of R1 and forward-oriented reverse-complemented R2 pathlets",
            "weight": "binary TF-IDF followed by row L2 normalization",
            "fit_excludes": [
                "source_label",
                "truth_sequence",
                "fragment_start",
                "realized_insert",
                "candidate_path",
            ],
            "singleton_features_retained_in_diagnostics_only": True,
            "factorization": "deterministic two-component non-negative matrix factorization",
        },
        "eligibility": {
            "minimum_informative_fragments_per_source": 4,
            "source_informative_definition": (
                "row contains an embedded pathlet occurring in exactly one known local source path; "
                "evaluation only"
            ),
            "correct_and_broken_must_both_be_eligible": True,
        },
        "selection_order": [
            "require all six genomes and at least 18 matched eligible positive cells",
            "maximize genome-macro correct-minus-broken balanced source accuracy",
            "maximize correct-link genome-macro balanced source accuracy",
            "maximize genome-macro distinct-factor decoding rate",
            "prefer shorter pathlets, lower support, and higher maximum fragment fraction",
        ],
        "gates": {
            "minimum_eligible_genomes": 6,
            "minimum_eligible_positive_cells": 18,
            "minimum_correct_balanced_accuracy": 0.75,
            "minimum_correct_minus_broken_balanced_accuracy": 0.05,
            "minimum_distinct_factor_decoding_rate": 0.75,
            "minimum_context_correct_minus_broken": 0.0,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "no_target_interpretation": (
            "descriptive factor balance only; a forced second factor is not a strain call"
        ),
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F3_DEVELOPMENT): sha256(V21F3_DEVELOPMENT),
            str(V21F3_AUDIT): sha256(V21F3_AUDIT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _tokens(sequence: str, bases: int) -> set[str]:
    return {
        sequence[start : start + bases]
        for start in range(len(sequence) - bases + 1)
        if set(sequence[start : start + bases]) <= {"A", "C", "G", "T"}
    }


def _source_paths(source: dict) -> dict[tuple[str, str], tuple[str, str]]:
    panel, sequences = _load_panel(source)
    output = {}
    for genome in panel:
        for locus in genome["loci"]:
            local, alternate, _ = _truth(genome, locus, sequences, source)
            output[(genome["accession"], locus["locus_id"])] = (
                local[LONG_START:LONG_END],
                alternate[LONG_START:LONG_END],
            )
    return output


def _label(fragment_id: str) -> int:
    if fragment_id.startswith("major:"):
        return 0
    if fragment_id.startswith("alternate:"):
        return 1
    raise ValueError(f"unknown development source label: {fragment_id}")


def _balanced_accuracy(labels: np.ndarray, assignments: np.ndarray) -> float:
    direct = 0.5 * (
        np.mean(assignments[labels == 0] == 0) + np.mean(assignments[labels == 1] == 1)
    )
    swapped = 0.5 * (
        np.mean(assignments[labels == 0] == 1) + np.mean(assignments[labels == 1] == 0)
    )
    return float(max(direct, swapped))


def _evaluate_arm(cell: dict, pairs: list, config: dict, paths: tuple[str, str]) -> dict:
    embedding = build_fragment_pathlet_embedding(
        pairs,
        pathlet_bases=config["pathlet_bases"],
        minimum_fragment_support=config["minimum_fragment_support"],
        maximum_fragment_fraction=config["maximum_fragment_fraction"],
    )
    basic = {
        "fragments": len(embedding.fragment_ids),
        "features": len(embedding.vocabulary),
        "matrix_nonzero": int(embedding.matrix.nnz),
    }
    if min(embedding.matrix.shape, default=0) < 2 or embedding.matrix.nnz == 0:
        return {**basic, "eligible": False, "reason": "matrix_too_small"}
    factors = factorize_fragment_pathlets(
        embedding,
        components=2,
        seed=SEED,
        maximum_iterations=500,
    )
    mass = np.sum(factors.fragment_membership, axis=0)
    if cell["sample_type"] == "no_target":
        return {
            **basic,
            "eligible": False,
            "reason": "no_target_descriptive_only",
            "minor_factor_mass_fraction": float(np.min(mass) / max(np.sum(mass), 1e-12)),
            "reconstruction_error": float(factors.reconstruction_error),
            "iterations": int(factors.iterations),
        }
    major_path, alternate_path = paths
    vocabulary = set(embedding.vocabulary)
    major_unique = (_tokens(major_path, config["pathlet_bases"]) - _tokens(alternate_path, config["pathlet_bases"])) & vocabulary
    alternate_unique = (_tokens(alternate_path, config["pathlet_bases"]) - _tokens(major_path, config["pathlet_bases"])) & vocabulary
    informative = []
    labels = []
    pair_by_id = {pair.pair_id: pair for pair in pairs}
    for row_index, fragment_id in enumerate(embedding.fragment_ids):
        pair = pair_by_id[fragment_id]
        observed = _tokens(pair.r1, config["pathlet_bases"])
        observed |= _tokens(reverse_complement(pair.r2), config["pathlet_bases"])
        if observed & (major_unique | alternate_unique):
            informative.append(row_index)
            labels.append(_label(fragment_id))
    label_array = np.asarray(labels, dtype=np.int64)
    source_counts = [int(np.sum(label_array == value)) for value in (0, 1)]
    if min(source_counts, default=0) < 4:
        return {
            **basic,
            "eligible": False,
            "reason": "insufficient_source_informative_fragments",
            "informative_source_counts": source_counts,
            "reconstruction_error": float(factors.reconstruction_error),
        }
    assignments = np.argmax(factors.fragment_membership[informative], axis=1)
    balanced = _balanced_accuracy(label_array, assignments)
    major_factor = factor_candidate_similarity(major_path, embedding, factors)
    alternate_factor = factor_candidate_similarity(alternate_path, embedding, factors)
    major_votes = candidate_fragment_similarity(major_path, embedding)[informative]
    alternate_votes = candidate_fragment_similarity(alternate_path, embedding)[informative]
    direct_assignments = (alternate_votes > major_votes).astype(np.int64)
    direct_balanced = 0.5 * (
        np.mean(direct_assignments[label_array == 0] == 0)
        + np.mean(direct_assignments[label_array == 1] == 1)
    )
    return {
        **basic,
        "eligible": True,
        "informative_source_counts": source_counts,
        "balanced_source_accuracy": balanced,
        "direct_candidate_balanced_accuracy": float(direct_balanced),
        "distinct_factor_decoding": bool(np.argmax(major_factor) != np.argmax(alternate_factor)),
        "major_factor_similarity": [float(value) for value in major_factor],
        "alternate_factor_similarity": [float(value) for value in alternate_factor],
        "minor_factor_mass_fraction": float(np.min(mass) / max(np.sum(mass), 1e-12)),
        "reconstruction_error": float(factors.reconstruction_error),
        "iterations": int(factors.iterations),
    }


def _configuration_rows(contract: dict, cells: list[dict], paths: dict, config: dict) -> list[dict]:
    rows = []
    for cell in cells:
        source_paths = paths[(cell["accession"], cell["locus_id"])]
        arms = {"correct": cell["pairs"], "broken": _broken_links(cell["pairs"])}
        for arm, pairs in arms.items():
            result = _evaluate_arm(cell, pairs, config, source_paths)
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
                    **result,
                }
            )
    return rows


def _macro(values: list[dict], key: str) -> float:
    by_genome = defaultdict(list)
    for row in values:
        by_genome[row["accession"]].append(float(row[key]))
    return float(np.mean([np.mean(rows) for rows in by_genome.values()])) if by_genome else 0.0


def _summarize(rows: list[dict], config: dict) -> dict:
    positive = [row for row in rows if row["sample_type"] == "two_strain"]
    indexed = {(row["cell_id"], row["arm"]): row for row in positive}
    cell_ids = sorted({row["cell_id"] for row in positive})
    matched_ids = [
        cell_id
        for cell_id in cell_ids
        if indexed[(cell_id, "correct")]["eligible"] and indexed[(cell_id, "broken")]["eligible"]
    ]
    correct = [indexed[(cell_id, "correct")] for cell_id in matched_ids]
    broken = [indexed[(cell_id, "broken")] for cell_id in matched_ids]
    correct_accuracy = _macro(correct, "balanced_source_accuracy")
    broken_accuracy = _macro(broken, "balanced_source_accuracy")

    def grouped(field: str) -> dict:
        output = {}
        for value in sorted({row[field] for row in correct}):
            correct_group = [row for row in correct if row[field] == value]
            broken_group = [row for row in broken if row[field] == value]
            correct_group_accuracy = _macro(correct_group, "balanced_source_accuracy")
            broken_group_accuracy = _macro(broken_group, "balanced_source_accuracy")
            correct_direct = _macro(correct_group, "direct_candidate_balanced_accuracy")
            broken_direct = _macro(broken_group, "direct_candidate_balanced_accuracy")
            output[value] = {
                "cells": len(correct_group),
                "correct_balanced_accuracy": correct_group_accuracy,
                "broken_balanced_accuracy": broken_group_accuracy,
                "paired_difference": correct_group_accuracy - broken_group_accuracy,
                "correct_direct_candidate_balanced_accuracy": correct_direct,
                "broken_direct_candidate_balanced_accuracy": broken_direct,
                "direct_candidate_paired_difference": correct_direct - broken_direct,
                "distinct_factor_decoding_rate": _macro(correct_group, "distinct_factor_decoding"),
            }
        return output

    correct_direct = _macro(correct, "direct_candidate_balanced_accuracy")
    broken_direct = _macro(broken, "direct_candidate_balanced_accuracy")
    no_target = [row for row in rows if row["sample_type"] == "no_target"]
    no_target_valid = [row for row in no_target if "minor_factor_mass_fraction" in row]
    return {
        "config": config,
        "matched_eligible_cells": len(matched_ids),
        "eligible_genomes": len({row["accession"] for row in correct}),
        "correct_balanced_accuracy": correct_accuracy,
        "broken_balanced_accuracy": broken_accuracy,
        "paired_difference": correct_accuracy - broken_accuracy,
        "distinct_factor_decoding_rate": _macro(correct, "distinct_factor_decoding"),
        "direct_candidate_balanced_accuracy": correct_direct,
        "broken_direct_candidate_balanced_accuracy": broken_direct,
        "direct_candidate_paired_difference": correct_direct - broken_direct,
        "contexts": grouped("context"),
        "geometries": grouped("geometry"),
        "no_target_valid_arms": len(no_target_valid),
        "no_target_mean_minor_factor_mass_fraction": (
            float(np.mean([row["minor_factor_mass_fraction"] for row in no_target_valid]))
            if no_target_valid
            else None
        ),
    }


def _selection_key(summary: dict, contract: dict) -> tuple:
    eligible = (
        summary["eligible_genomes"] >= contract["gates"]["minimum_eligible_genomes"]
        and summary["matched_eligible_cells"] >= contract["gates"]["minimum_eligible_positive_cells"]
    )
    config = summary["config"]
    return (
        int(eligible),
        summary["paired_difference"],
        summary["correct_balanced_accuracy"],
        summary["distinct_factor_decoding_rate"],
        -config["pathlet_bases"],
        -config["minimum_fragment_support"],
        config["maximum_fragment_fraction"],
    )


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4a contract changed")
    contract = json.loads(CONTRACT.read_text())
    source = json.loads(V21B_CONTRACT.read_text())
    v21f3 = json.loads(V21F3_CONTRACT.read_text())
    cells = [cell for cell in _long_cells(v21f3, source) if cell["technical_seed"] == TECHNICAL_SEED]
    paths = _source_paths(source)
    configurations = []
    for bases, support, fraction in product(PATHLET_BASES, MINIMUM_SUPPORT, MAXIMUM_FRACTION):
        configurations.append(
            {
                "config_id": f"p{bases}_s{support}_f{fraction:.2f}",
                "pathlet_bases": bases,
                "minimum_fragment_support": support,
                "maximum_fragment_fraction": fraction,
            }
        )
    all_rows = []
    summaries = []
    for config in configurations:
        rows = _configuration_rows(contract, cells, paths, config)
        all_rows.extend(rows)
        summaries.append(_summarize(rows, config))
    selected = max(summaries, key=lambda row: _selection_key(row, contract))
    selected_rows = [row for row in all_rows if row["config_id"] == selected["config"]["config_id"]]
    repeated = _configuration_rows(contract, cells, paths, selected["config"])
    deterministic = json.dumps(selected_rows, sort_keys=True) == json.dumps(repeated, sort_keys=True)
    peak = _peak_rss_gib()
    gates = {
        "eligible_panel": (
            selected["eligible_genomes"] >= contract["gates"]["minimum_eligible_genomes"]
            and selected["matched_eligible_cells"] >= contract["gates"]["minimum_eligible_positive_cells"]
        ),
        "correct_accuracy": (
            selected["correct_balanced_accuracy"]
            >= contract["gates"]["minimum_correct_balanced_accuracy"]
        ),
        "pairing_gain": (
            selected["paired_difference"]
            >= contract["gates"]["minimum_correct_minus_broken_balanced_accuracy"]
        ),
        "distinct_factor_decoding": (
            selected["distinct_factor_decoding_rate"]
            >= contract["gates"]["minimum_distinct_factor_decoding_rate"]
        ),
        "context_nonregression": all(
            row["paired_difference"] >= contract["gates"]["minimum_context_correct_minus_broken"]
            for row in selected["contexts"].values()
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
