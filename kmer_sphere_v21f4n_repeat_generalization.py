"""Freeze and run V21f4n multi-locus repeat-state generalization."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import resource
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import SeqIO

from helixatlas_path import (
    PairObservation,
    RepeatGeneralizationConfig,
    RepeatStateConfig,
    SphereCorridorConfig,
    collapse_repeat_explanations,
    infer_layered_repeat_state,
    observability,
    rank_sphere_path_frontier,
)
from helixatlas_path.residual_path import ResidualPathConfig
from kmer_sphere_v21b_observable_benchmark import (
    CONTRACT as V21B_CONTRACT,
    PANEL as V21B_PANEL,
    sha256,
    text_sha256,
)
from kmer_sphere_v21f4m_repeat_state import (
    CONTRACT as V21F4M_CONTRACT,
    DEVELOPMENT as V21F4M_RESULT,
)
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/52"
PREREG = Path("docs/kmer-sphere-v21f4n-repeat-generalization-preregistration.md")
SOURCE = Path("helixatlas_path/repeat_generalization.py")
CONTRACT = Path("results/kmer_sphere_v21f4n_repeat_generalization_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4n_repeat_generalization_development.json")
CONTRACT_SHA256 = "31e454476384da36d0fd8d80e7a0431e32520b210de41170b651e05eb446c911"
SEED = 2026081805
LOCAL_LENGTH = 600
REGION_START = 260
REGION_END = 340
PATH_START = 220
PATH_END = 380
DEVELOPMENT_ACCESSIONS = ("GCF_009493705.1", "GCF_019249765.2")
VALIDATION_ACCESSIONS = ("GCF_051861795.1", "GCF_949820605.1")
TECHNICAL_SEEDS = (2026081805, 2026081806)
SCREEN = (
    (3, "perfect", 0.5, 220, "constant"),
    (3, "perfect", 2.0, 420, "cycle"),
    (3, "interrupted", 0.5, 420, "cycle"),
    (3, "interrupted", 2.0, 220, "constant"),
    (5, "perfect", 0.5, 220, "cycle"),
    (5, "perfect", 2.0, 420, "constant"),
    (5, "interrupted", 0.5, 420, "constant"),
    (5, "interrupted", 2.0, 220, "cycle"),
    (8, "perfect", 0.5, 420, "constant"),
    (8, "perfect", 2.0, 220, "cycle"),
    (8, "interrupted", 0.5, 220, "cycle"),
    (8, "interrupted", 2.0, 420, "constant"),
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _load_longest(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        records = list(SeqIO.parse(handle, "fasta"))
    return str(max(records, key=lambda row: len(row.seq)).seq).upper()


def _fasta_paths() -> dict[str, Path]:
    return {accession: Path(path) for accession, _, path in V21B_PANEL}


def _minimal_period(word: str) -> int:
    for period in range(1, len(word) + 1):
        if all(word[index] == word[index % period] for index in range(len(word))):
            return period
    return len(word)


def _choose_new_loci(sequence: str, accession: str, prior: list[dict]) -> list[dict]:
    occupied = [row["contig_start"] for row in prior]
    rng = np.random.default_rng(
        int.from_bytes(hashlib.sha256(f"{SEED}:{accession}".encode()).digest()[:8], "big")
    )
    output = []
    candidates = rng.permutation(np.arange(5000, len(sequence) - 5000, 1291))
    for position in candidates:
        if len(output) == 2:
            break
        start = int(position) - LOCAL_LENGTH // 2
        local = sequence[start : start + LOCAL_LENGTH]
        motif_bases = (6, 10)[len(output)]
        motif = local[200 : 200 + motif_bases]
        entrance, exit_node = local[PATH_START : PATH_START + 20], local[PATH_END - 20 : PATH_END]
        if len(local) != LOCAL_LENGTH or set(local) != set(local) & set("ACGT"):
            continue
        if _minimal_period(motif) != motif_bases:
            continue
        if sequence.count(entrance) != 1 or sequence.count(exit_node) != 1:
            continue
        if any(abs(start - value) < 3000 for value in occupied):
            continue
        occupied.append(start)
        output.append({
            "locus_id": f"{accession}_v21f4n_{len(output) + 1}",
            "contig_start": start,
            "local_sha256": text_sha256(local),
            "motif_bases": motif_bases,
            "motif_sha256": text_sha256(motif),
            "entrance_sha256": text_sha256(entrance),
            "exit_sha256": text_sha256(exit_node),
        })
    if len(output) != 2:
        raise RuntimeError(f"unable to freeze two new repeat loci for {accession}")
    return output


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["sample_type"], row.get("copies", "none"),
        row.get("topology", "none"), row.get("alternate_depth", 0), row["insert_mean"],
        row["quality_profile"], row["technical_seed"],
    )
    return ":".join(map(str, values))


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    by_accession = {row["accession"]: row for row in v21b["panel"]}
    paths = _fasta_paths()
    panel = []
    cells = []
    for accession in DEVELOPMENT_ACCESSIONS + VALIDATION_ACCESSIONS:
        sequence = _load_longest(paths[accession])
        loci = _choose_new_loci(sequence, accession, by_accession[accession]["loci"])
        split = "development" if accession in DEVELOPMENT_ACCESSIONS else "internal_validation"
        panel.append({
            "accession": accession,
            "split": split,
            "fasta_path": str(paths[accession]),
            "fasta_sha256": sha256(paths[accession]),
            "longest_contig_sha256": text_sha256(sequence),
            "loci": loci,
        })
        for locus in loci:
            for copies, topology, depth, insert, quality in SCREEN:
                for technical_seed in TECHNICAL_SEEDS:
                    row = {
                        "accession": accession, "split": split, "locus_id": locus["locus_id"],
                        "sample_type": "two_strain", "copies": copies, "topology": topology,
                        "alternate_depth": depth, "insert_mean": insert,
                        "quality_profile": quality, "technical_seed": technical_seed,
                    }
                    row["cell_id"] = _cell_id(row)
                    cells.append(row)
            for insert in (220, 420):
                for quality in ("constant", "cycle"):
                    for technical_seed in TECHNICAL_SEEDS:
                        row = {
                            "accession": accession, "split": split, "locus_id": locus["locus_id"],
                            "sample_type": "no_target", "insert_mean": insert,
                            "quality_profile": quality, "technical_seed": technical_seed,
                        }
                        row["cell_id"] = _cell_id(row)
                        cells.append(row)
    cells.sort(key=lambda row: hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest())
    model = RepeatStateConfig(
        event_kmer=21, minimum_event_fragments=2, minimum_error_log_surprisal=6.0,
        fallback_phred=20, minimum_motif_bases=2, maximum_motif_bases=20,
        minimum_repeat_copies=3, minimum_copy_number=2, maximum_copy_number=10,
        flow_overdispersion=0.25, credible_mass=0.95,
    )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4n_repeat_generalization",
        "status": "frozen_before_caller_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "source genome by locus; factor cells and seeds are nested technical observations",
        "panel": panel,
        "cells": cells,
        "counts": {
            "genomes": len(panel), "genome_loci": sum(len(row["loci"]) for row in panel),
            "positive_cells": sum(row["sample_type"] == "two_strain" for row in cells),
            "no_target_cells": sum(row["sample_type"] == "no_target" for row in cells),
        },
        "screen": [
            {"copies": c, "topology": t, "alternate_depth": d, "insert_mean": i, "quality_profile": q}
            for c, t, d, i, q in SCREEN
        ],
        "fixed_repeat_state_model": model.__dict__,
        "fixed_preprocessing": {"collapse_exact_duplicate_pairs": True},
        "fixed_corridor": {
            "kmer": 21, "path_edges": PATH_END - PATH_START - 20,
            "beam_width": 128, "maximum_paths": 64, "maximum_repeat_edges": 100,
            "insert_sd": 15, "scoring_flank_bases": 80,
        },
        "evaluation": {
            "truth_class_and_exact_condition": "all_truth_edges_observed",
            "copy_coverage_condition": "perfect topology and flow identifiable",
            "aggregation": "report cell counts but gate each split at genome-locus level",
        },
        "gates": {
            "maximum_no_target_report_rate": 0.02,
            "minimum_truth_class_coverage": 0.95,
            "minimum_complete_genome_loci": 1,
            "minimum_singleton_rejection": 0.99,
            "minimum_replicated_event_retention": 0.90,
            "minimum_duplicate_error_rejection": 1.0,
            "minimum_copy_credible_coverage": 0.90,
            "higher_depth_median_width_nonincreasing": True,
            "maximum_false_unique_unidentifiable": 0,
            "zero_reference_candidates": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "caller_input_excludes": [
            "truth_sequence", "source_label", "fragment_start", "realized_insert",
            "observability", "reference_candidate_sequences", "permutation_null",
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG), str(SOURCE): sha256(SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F4M_CONTRACT): sha256(V21F4M_CONTRACT),
            str(V21F4M_RESULT): sha256(V21F4M_RESULT),
        },
        "stopping_rule": "failure freezes the boundary; internal validation cannot tune the model",
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _construct_alternate(local: str, motif_bases: int, copies: int, topology: str) -> tuple[str, str]:
    motif = local[200 : 200 + motif_bases]
    repeated = list(motif * copies)
    if topology == "interrupted":
        index = (copies // 2) * motif_bases + motif_bases // 2
        repeated[index] = next(base for base in "ACGT" if base != repeated[index])
    replacement = "".join(repeated) + local[REGION_START + len(repeated) : REGION_END]
    if len(replacement) != REGION_END - REGION_START:
        raise RuntimeError("repeat replacement does not preserve local length")
    return local[:REGION_START] + replacement + local[REGION_END:], motif


def _quality_scores(profile: str, read_length: int) -> np.ndarray:
    if profile == "constant":
        return np.full(read_length, 27, dtype=np.int64)
    return np.rint(np.linspace(35, 20, read_length)).astype(np.int64)


def _add_profile_errors(sequence: str, scores: np.ndarray, rng: np.random.Generator) -> str:
    values = np.asarray(list(sequence))
    probabilities = 10 ** (-scores / 10)
    for index in np.flatnonzero(rng.random(len(values)) < probabilities):
        values[index] = rng.choice([base for base in "ACGT" if base != values[index]])
    return "".join(values)


def _simulate_pairs(
    sequence: str, coverage: float, insert_mean: int, quality_profile: str,
    rng: np.random.Generator, prefix: str,
) -> list[PairObservation]:
    read_length = 150
    count = int(rng.poisson(coverage * len(sequence) / (2 * read_length)))
    scores = _quality_scores(quality_profile, read_length)
    quality = "".join(chr(int(score) + 33) for score in scores)
    output = []
    for index in range(count):
        insert = int(np.clip(round(rng.normal(insert_mean, 15)), read_length, len(sequence)))
        start = int(rng.integers(0, len(sequence) - insert + 1))
        fragment = sequence[start : start + insert]
        first = _add_profile_errors(fragment[:read_length], scores, rng)
        second = _add_profile_errors(reverse_complement(fragment[-read_length:]), scores, rng)
        output.append(PairObservation(f"{prefix}:{index}", first, second, quality, quality))
    return output


def _opaque_shuffle(pairs: list[PairObservation], rng: np.random.Generator) -> list[PairObservation]:
    order = rng.permutation(len(pairs))
    return [
        PairObservation(f"fragment:{index:04d}", pairs[int(source)].r1, pairs[int(source)].r2,
                        pairs[int(source)].q1, pairs[int(source)].q2)
        for index, source in enumerate(order)
    ]


def _residual_config() -> ResidualPathConfig:
    return ResidualPathConfig(
        kmer=21, path_edges=PATH_END - PATH_START - 20, beam_width=128,
        minimum_replicated_edge_fragments=2, minimum_residual_fragments=2,
        minimum_net_gain=0.0, fallback_base_error_rate=0.01,
        maximum_node_visits=12, maximum_edge_visits=10,
        maximum_repeat_edges=100, singleton_edge_penalty=0.25,
    )


def _corridor_config(insert_mean: int) -> SphereCorridorConfig:
    return SphereCorridorConfig(
        expected_insert_mean=insert_mean, insert_sd=15, read_length=150,
        mapping_kmer=21, minimum_mapping_kmers=3, maximum_joint_placements=32,
        scoring_flank_bases=80, maximum_paths=64, missing_log_likelihood=-6.0,
        alternate_fractions=(0.05, 0.10, 0.20, 0.30, 0.40), pair_score_weight=1.0,
    )


def _repeat_config() -> RepeatGeneralizationConfig:
    return RepeatGeneralizationConfig(repeat_state=RepeatStateConfig(
        event_kmer=21, minimum_event_fragments=2, minimum_error_log_surprisal=6.0,
        fallback_phred=20, minimum_motif_bases=2, maximum_motif_bases=20,
        minimum_repeat_copies=3, minimum_copy_number=2, maximum_copy_number=10,
        flow_overdispersion=0.25, credible_mass=0.95,
    ))


def _materialize_cell(row: dict, local: str) -> tuple[list[PairObservation], str | None, str, str | None]:
    seed = int.from_bytes(hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest()[:8], "big")
    rng = np.random.default_rng(seed)
    major = _simulate_pairs(local, 10.0, row["insert_mean"], row["quality_profile"], rng, "major")
    alternate = motif = None
    pairs = major
    if row["sample_type"] == "two_strain":
        alternate, motif = _construct_alternate(
            local, row["motif_bases"], row["copies"], row["topology"]
        )
        pairs += _simulate_pairs(
            alternate, row["alternate_depth"], row["insert_mean"],
            row["quality_profile"], rng, "alternate",
        )
    return _opaque_shuffle(pairs, rng), alternate, local, motif


def _run_cell(row: dict, local: str) -> dict:
    pairs, alternate, major, motif = _materialize_cell(row, local)
    truth_path = alternate[PATH_START:PATH_END] if alternate else None
    visible = observability(pairs, truth_path, 21) if truth_path else None
    result = rank_sphere_path_frontier(
        pairs, major[PATH_START:PATH_START + 20], major[PATH_END - 20:PATH_END],
        _residual_config(), _corridor_config(row["insert_mean"]),
    )
    presence = result.get("presence_status", result["status"])
    reported = presence == "h1_added" and bool(result.get("rows"))
    output = {
        **row, "pair_count": len(pairs), "presence_status": presence, "reported": reported,
        "raw_path_count": result.get("path_count", 0),
        "reference_candidate_count": result.get("reference_candidate_count", 0),
        "truth_edge_observable_fraction": visible["truth_edge_observable_fraction"] if visible else None,
        "all_truth_edges_observed": visible["all_truth_edges_observed"] if visible else None,
    }
    if not reported:
        return output
    layered = infer_layered_repeat_state(pairs, result["rows"], result["major_path"], _repeat_config())
    denoised = layered["denoised"]
    top = denoised["classes"][0]
    truth_hash = hashlib.sha256(truth_path.encode("ascii")).hexdigest() if truth_path else None
    truth_class = next(
        (group for group in denoised["classes"] if truth_hash in group["member_sequence_sha256"]), None
    )
    flow = layered["flow"]
    output.update({
        "effective_molecules": layered["duplicates"]["effective_molecules"],
        "duplicates_removed": layered["duplicates"]["duplicate_observations_removed"],
        "denoised_class_count": denoised["class_count"],
        "top_class_member_count": top["member_count"],
        "top_class_contains_truth": truth_class is not None and truth_class["rank"] == 1,
        "truth_class_rank": truth_class["rank"] if truth_class else None,
        "top_representative_is_truth": top["representative_sequence"] == truth_path if truth_path else None,
        "flow_status": flow["status"] if flow else None,
        "copy_credible_numbers": flow.get("credible_copy_numbers", []) if flow else [],
        "copy_credible_width": len(flow.get("credible_copy_numbers", [])) if flow else None,
        "copy_truth_covered": row.get("copies") in flow.get("credible_copy_numbers", []) if flow and row.get("topology") == "perfect" else None,
        "repeat_family_detected": bool(flow and flow.get("repeat")),
        "motif_sha256": text_sha256(motif) if motif else None,
    })
    return output


def _process_controls() -> dict:
    rng = np.random.default_rng(SEED)
    center = "".join(rng.choice(list("ACGT"), 100))
    def changed(position: int) -> str:
        values = list(center)
        values[position] = next(base for base in "ACGT" if base != values[position])
        return "".join(values)
    singleton, replicated = changed(40), changed(70)
    rows = [
        {"sequence": center, "edge_score": 10.0, "paired_score_posterior": 0.2},
        {"sequence": singleton, "edge_score": 9.0, "paired_score_posterior": 0.4},
        {"sequence": replicated, "edge_score": 8.0, "paired_score_posterior": 0.4},
    ]
    pairs = [
        PairObservation("single", singleton, "", "I" * 100, ""),
        PairObservation("true:1", replicated, "", "I" * 100, ""),
        PairObservation("true:2", replicated, "", "I" * 100, ""),
    ]
    inferred = infer_layered_repeat_state(pairs, rows, center, _repeat_config())
    members = {
        member["raw_sequence_sha256"]: member
        for group in inferred["denoised"]["classes"] for member in group["members"]
    }
    singleton_hash = hashlib.sha256(singleton.encode()).hexdigest()
    replicated_hash = hashlib.sha256(replicated.encode()).hexdigest()
    duplicate_pairs = [
        PairObservation("dup:1", singleton, "", "I" * 100, ""),
        PairObservation("dup:2", singleton, "", "I" * 100, ""),
    ]
    duplicate = infer_layered_repeat_state(
        duplicate_pairs,
        rows[:2],
        center,
        _repeat_config(),
    )
    common = {
        "entry": "ENTRY", "exit": "EXIT", "repeat_family": "ACGT",
        "credible_copy_numbers": [4, 5, 6], "denoised_event_signature": ["repeat"],
        "length_evidence_signature": ["unspanned"],
    }
    ambiguous = collapse_repeat_explanations([
        {**common, "sequence": "AAAACGTACGTCCCC", "posterior": 0.5},
        {**common, "sequence": "AAAACGTACGTGGGG", "posterior": 0.5},
    ])
    duplicate_member = next(
        member for group in duplicate["denoised"]["classes"] for member in group["members"]
        if member["raw_sequence_sha256"] == singleton_hash
    )
    return {
        "singleton_rejected": members[singleton_hash]["retained_events"] == 0,
        "replicated_event_retained": members[replicated_hash]["retained_events"] == 1,
        "duplicate_error_rejected": duplicate_member["retained_events"] == 0,
        "duplicate_effective_molecules": duplicate["duplicates"]["effective_molecules"],
        "false_unique_unidentifiable": int(ambiguous["classes"][0]["member_count"] == 1),
    }


def _aggregate(rows: list[dict], controls: dict, gates: dict) -> dict:
    output = {}
    for split in ("development", "internal_validation"):
        subset = [row for row in rows if row["split"] == split]
        positives = [row for row in subset if row["sample_type"] == "two_strain"]
        nulls = [row for row in subset if row["sample_type"] == "no_target"]
        complete = [row for row in positives if row["all_truth_edges_observed"]]
        complete_units = {(row["accession"], row["locus_id"]) for row in complete}
        truth_class = sum(row.get("top_class_contains_truth", False) for row in complete)
        flow = [row for row in positives if row["topology"] == "perfect" and row.get("flow_status") in {"unique", "bounded"}]
        widths = {
            depth: [row["copy_credible_width"] for row in flow if row["alternate_depth"] == depth]
            for depth in (0.5, 2.0)
        }
        medians = {str(depth): float(np.median(values)) if values else None for depth, values in widths.items()}
        copy_coverage = sum(row.get("copy_truth_covered", False) for row in flow) / len(flow) if flow else 0.0
        metrics = {
            "positive_cells": len(positives), "no_target_cells": len(nulls),
            "complete_observable_cells": len(complete), "complete_genome_loci": len(complete_units),
            "truth_class_coverage": truth_class / len(complete) if complete else 0.0,
            "no_target_report_rate": sum(row["reported"] for row in nulls) / len(nulls),
            "flow_identifiable_perfect_cells": len(flow), "copy_credible_coverage": copy_coverage,
            "median_copy_width_by_depth": medians,
        }
        checks = {
            "no_target_specificity": metrics["no_target_report_rate"] <= gates["maximum_no_target_report_rate"],
            "complete_units": metrics["complete_genome_loci"] >= gates["minimum_complete_genome_loci"],
            "truth_class_coverage": metrics["truth_class_coverage"] >= gates["minimum_truth_class_coverage"],
            "singleton_rejection": float(controls["singleton_rejected"]) >= gates["minimum_singleton_rejection"],
            "replicated_event_retention": float(controls["replicated_event_retained"]) >= gates["minimum_replicated_event_retention"],
            "duplicate_error_rejection": float(controls["duplicate_error_rejected"]) >= gates["minimum_duplicate_error_rejection"],
            "copy_credible_coverage": metrics["copy_credible_coverage"] >= gates["minimum_copy_credible_coverage"],
            "copy_width_nonincreasing": (
                medians["0.5"] is not None and medians["2.0"] is not None
                and medians["2.0"] <= medians["0.5"]
            ),
            "unidentifiable_not_unique": controls["false_unique_unidentifiable"] <= gates["maximum_false_unique_unidentifiable"],
        }
        output[split] = {"metrics": metrics, "gates": checks, "passed": all(checks.values())}
    return output


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4n contract changed")
    contract = json.loads(CONTRACT.read_text())
    paths = _fasta_paths()
    locals_by_locus = {}
    for panel in contract["panel"]:
        sequence = _load_longest(paths[panel["accession"]])
        for locus in panel["loci"]:
            local = sequence[locus["contig_start"] : locus["contig_start"] + LOCAL_LENGTH]
            if text_sha256(local) != locus["local_sha256"]:
                raise RuntimeError(f"frozen locus changed: {locus['locus_id']}")
            locals_by_locus[locus["locus_id"]] = (local, locus["motif_bases"])
    rows = []
    for row in contract["cells"]:
        local, motif_bases = locals_by_locus[row["locus_id"]]
        materialized = {**row, "motif_bases": motif_bases}
        rows.append(_run_cell(materialized, local))
    controls = _process_controls()
    summary = _aggregate(rows, controls, contract["gates"])
    repeated_controls = _process_controls()
    cross_cutting = {
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "deterministic_controls": controls == repeated_controls,
        "memory": _peak_rss_gib() <= contract["gates"]["maximum_peak_rss_gib"],
    }
    passed = all(value["passed"] for value in summary.values()) and all(cross_cutting.values())
    payload = {
        "experiment": contract["experiment"], "contract_sha256": CONTRACT_SHA256,
        "reserved_heldout_opened": False, "controls": controls, "summary": summary,
        "cross_cutting_gates": cross_cutting, "passed": passed,
        "internal_validation_tuning_authorized": False,
        "v21g_authorized": False,
        "peak_rss_gib": _peak_rss_gib(), "rows": rows,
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
    prepare_contract() if arguments.prepare_contract else run_development()


if __name__ == "__main__":
    main()
