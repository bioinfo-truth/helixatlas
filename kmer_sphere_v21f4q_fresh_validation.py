"""Freeze and run the prospective V21f4q fresh-genome/locus validation."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import resource
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

from helixatlas_path import (
    PairObservation,
    infer_layered_repeat_state,
    observability,
    rank_block_aware_classes,
    rank_sphere_path_frontier,
    score_residual_path_blocks,
)
from helixatlas_path.likelihood import FragmentLikelihoodConfig, _common_scoring_flanks
from helixatlas_path.paired_residual import _unlinked_mates
from kmer_sphere_v21b_observable_benchmark import CONTRACT as V21B_CONTRACT
from kmer_sphere_v21b_observable_benchmark import sha256, text_sha256
from kmer_sphere_v21f4n_repeat_generalization import (
    LOCAL_LENGTH,
    PATH_END,
    PATH_START,
    _construct_alternate,
    _corridor_config,
    _load_longest,
    _opaque_shuffle,
    _repeat_config,
    _residual_config,
    _simulate_pairs,
)
from kmer_sphere_v21f4o_residual_path_blocks import _block_config
from kmer_sphere_v21f4p_block_aware_classes import (
    CONTRACT as V21F4P_CONTRACT,
    DEVELOPMENT as V21F4P_DEVELOPMENT,
    LIKELIHOOD_RATIO_FLOOR,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/58"
PREREG = Path("docs/kmer-sphere-v21f4q-fresh-validation-preregistration.md")
CONTRACT = Path("results/kmer_sphere_v21f4q_fresh_validation_contract.json")
VALIDATION = Path("results/kmer_sphere_v21f4q_fresh_validation.json")
CONTRACT_SHA256 = "0f3027cdac0f10b4deabc6ee2ce4bd45ceaee14f530862e0d86233e7bd10b6c7"
SEED = 2026081817
ACCESSIONS = (
    "GCF_026095235.1",
    "GCF_032452695.1",
    "GCF_032490555.1",
    "GCF_949820655.1",
)
TECHNICAL_SEEDS = (2026081817, 2026081818)
POSITIVE_SCREEN = (
    (3, "perfect", 0.5, 220, "cycle"),
    (3, "interrupted", 2.0, 420, "constant"),
    (5, "perfect", 0.5, 420, "constant"),
    (5, "interrupted", 2.0, 220, "cycle"),
    (8, "perfect", 2.0, 420, "cycle"),
    (8, "interrupted", 0.5, 220, "constant"),
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _fasta_path(accession: str) -> Path:
    matches = sorted(Path("data/ncbi/refseq/bacteria").glob(f"{accession}/*genomic.fna.gz"))
    if len(matches) != 1:
        raise RuntimeError(f"expected one FASTA for {accession}, found {len(matches)}")
    return matches[0]


def _minimal_period(word: str) -> int:
    for period in range(1, len(word) + 1):
        if all(word[index] == word[index % period] for index in range(len(word))):
            return period
    return len(word)


def _choose_loci(sequence: str, accession: str) -> list[dict]:
    rng = np.random.default_rng(
        int.from_bytes(hashlib.sha256(f"{SEED}:{accession}:loci".encode()).digest()[:8], "big")
    )
    output: list[dict] = []
    occupied: list[int] = []
    for position in rng.permutation(np.arange(5000, len(sequence) - 5000, 1291)):
        if len(output) == 2:
            break
        start = int(position) - LOCAL_LENGTH // 2
        local = sequence[start : start + LOCAL_LENGTH]
        motif_bases = (6, 10)[len(output)]
        motif = local[200 : 200 + motif_bases]
        entrance = local[PATH_START : PATH_START + 20]
        exit_node = local[PATH_END - 20 : PATH_END]
        if len(local) != LOCAL_LENGTH or set(local) - set("ACGT"):
            continue
        if _minimal_period(motif) != motif_bases:
            continue
        if sequence.count(entrance) != 1 or sequence.count(exit_node) != 1:
            continue
        if any(abs(start - previous) < 3000 for previous in occupied):
            continue
        occupied.append(start)
        output.append({
            "locus_id": f"{accession}_v21f4q_{len(output) + 1}",
            "contig_start": start,
            "local_sha256": text_sha256(local),
            "motif_bases": motif_bases,
            "motif_sha256": text_sha256(motif),
            "entrance_sha256": text_sha256(entrance),
            "exit_sha256": text_sha256(exit_node),
        })
    if len(output) != 2:
        raise RuntimeError(f"unable to select two loci for {accession}")
    return output


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["sample_type"],
        row.get("copies", "none"), row.get("topology", "none"),
        row.get("alternate_depth", 0), row["insert_mean"],
        row["quality_profile"], row["technical_seed"],
    )
    return ":".join(map(str, values))


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f4p = json.loads(V21F4P_DEVELOPMENT.read_text())
    if not v21f4p["passed"] or not v21f4p["fresh_validation_authorized"]:
        raise RuntimeError("V21f4p did not authorize fresh validation")
    v21b_accessions = {row["accession"] for row in v21b["panel"]}
    if set(ACCESSIONS) & v21b_accessions:
        raise RuntimeError("fresh validation accession overlaps V21b")

    panel = []
    cells = []
    for accession in ACCESSIONS:
        path = _fasta_path(accession)
        sequence = _load_longest(path)
        loci = _choose_loci(sequence, accession)
        panel.append({
            "accession": accession,
            "fasta_path": str(path),
            "fasta_sha256": sha256(path),
            "longest_contig_sha256": text_sha256(sequence),
            "loci": loci,
        })
        for locus in loci:
            for copies, topology, depth, insert, quality in POSITIVE_SCREEN:
                for technical_seed in TECHNICAL_SEEDS:
                    row = {
                        "accession": accession,
                        "locus_id": locus["locus_id"],
                        "sample_type": "two_strain",
                        "copies": copies,
                        "topology": topology,
                        "alternate_depth": depth,
                        "insert_mean": insert,
                        "quality_profile": quality,
                        "technical_seed": technical_seed,
                    }
                    row["cell_id"] = _cell_id(row)
                    cells.append(row)
            for insert, quality in ((220, "constant"), (420, "cycle")):
                for technical_seed in TECHNICAL_SEEDS:
                    row = {
                        "accession": accession,
                        "locus_id": locus["locus_id"],
                        "sample_type": "no_target",
                        "insert_mean": insert,
                        "quality_profile": quality,
                        "technical_seed": technical_seed,
                    }
                    row["cell_id"] = _cell_id(row)
                    cells.append(row)
            for sample_type, insert, quality in (
                ("systematic_error", 220, "constant"),
                ("chimera", 420, "cycle"),
            ):
                for technical_seed in TECHNICAL_SEEDS:
                    row = {
                        "accession": accession,
                        "locus_id": locus["locus_id"],
                        "sample_type": sample_type,
                        "insert_mean": insert,
                        "quality_profile": quality,
                        "technical_seed": technical_seed,
                    }
                    row["cell_id"] = _cell_id(row)
                    cells.append(row)
    cells.sort(key=lambda row: hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest())
    counts = {kind: sum(row["sample_type"] == kind for row in cells) for kind in (
        "two_strain", "no_target", "systematic_error", "chimera"
    )}
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4q_fresh_validation",
        "status": "frozen_before_caller_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome by locus; factor cells and seeds are nested",
        "panel": panel,
        "cells": cells,
        "counts": {
            "genomes": len(panel),
            "genome_loci": sum(len(row["loci"]) for row in panel),
            **counts,
        },
        "positive_screen": [
            {
                "copies": copies, "topology": topology, "alternate_depth": depth,
                "insert_mean": insert, "quality_profile": quality,
            }
            for copies, topology, depth, insert, quality in POSITIVE_SCREEN
        ],
        "fixed_stack": {
            "presence": "V21f4o exact-duplicate-collapsed fragment block lower bound",
            "identity": "V21f4p maximum-member block class score",
            "likelihood_ratio_floor": LIKELIHOOD_RATIO_FLOOR,
            "sphere_beam_width": 128,
            "sphere_maximum_paths": 64,
            "minimum_single_fragment_events": 3,
            "minimum_supporting_fragments": 2,
            "reference_candidates": 0,
        },
        "control_models": {
            "systematic_error": {
                "selected_fragment_fraction": 0.25,
                "miscoded_read_cycles": [45, 46, 47],
                "quality_is_misleadingly_unchanged": True,
                "shared_genome_coordinate_path": False,
            },
            "chimera": {
                "selected_fragment_fraction": 0.25,
                "heterogeneous_read_breakpoints": "60 through 90",
                "mate_source_rotated": True,
                "shared_genome_coordinate_path": False,
            },
        },
        "evaluation": {
            "primary_condition": "all_truth_edges_observed",
            "primary_aggregation": "mean of genome-locus rates",
            "technical_rows_are_not_independent_replicates": True,
        },
        "gates": {
            "minimum_complete_genome_loci": 6,
            "minimum_unit_macro_presence": 0.80,
            "minimum_unit_macro_truth_in_top_set": 0.90,
            "minimum_unit_macro_exact_representative": 0.80,
            "minimum_per_genome_exact_representative": 0.01,
            "maximum_no_target_h1_rate": 0.02,
            "maximum_systematic_false_unique": 0,
            "maximum_chimera_false_unique": 0,
            "maximum_median_top_set_members": 6,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "caller_input_excludes": [
            "truth_sequence", "source_label", "sample_type", "fragment_start",
            "realized_insert", "observability", "reference_candidate_sequences",
            "permutation_null",
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/residual_blocks.py": sha256(Path("helixatlas_path/residual_blocks.py")),
            "helixatlas_path/block_classes.py": sha256(Path("helixatlas_path/block_classes.py")),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F4P_CONTRACT): sha256(V21F4P_CONTRACT),
            str(V21F4P_DEVELOPMENT): sha256(V21F4P_DEVELOPMENT),
        },
        "stopping_rule": (
            "any failed conjunctive gate freezes this validation boundary without repair; "
            "V21b reserved heldout remains sealed"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _change_base(base: str) -> str:
    return "ACGT"[("ACGT".index(base) + 1) % 4]


def _systematic_cycle_errors(
    pairs: list[PairObservation], rng: np.random.Generator
) -> list[PairObservation]:
    selected = set(int(value) for value in rng.choice(
        len(pairs), size=max(2, round(len(pairs) * 0.25)), replace=False
    ))
    output = []
    for index, pair in enumerate(pairs):
        r1, r2 = list(pair.r1), list(pair.r2)
        if index in selected:
            for cycle in (45, 46, 47):
                if cycle < len(r1):
                    r1[cycle] = _change_base(r1[cycle])
                if cycle < len(r2):
                    r2[cycle] = _change_base(r2[cycle])
        output.append(PairObservation(pair.pair_id, "".join(r1), "".join(r2), pair.q1, pair.q2))
    return output


def _heterogeneous_chimeras(
    pairs: list[PairObservation], rng: np.random.Generator
) -> list[PairObservation]:
    count = max(2, round(len(pairs) * 0.25))
    selected = list(map(int, rng.choice(len(pairs), size=count, replace=False)))
    donors = selected[1:] + selected[:1]
    donor_by_index = dict(zip(selected, donors, strict=True))
    output = []
    for index, pair in enumerate(pairs):
        if index not in donor_by_index:
            output.append(pair)
            continue
        donor = pairs[donor_by_index[index]]
        breakpoint = 60 + index % 31
        r1 = pair.r1[:breakpoint] + donor.r1[breakpoint:]
        r2 = donor.r2
        output.append(PairObservation(pair.pair_id, r1, r2, pair.q1, donor.q2))
    return output


def _materialize_cell(row: dict, local: str, motif_bases: int) -> tuple[list[PairObservation], str | None]:
    seed = int.from_bytes(hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest()[:8], "big")
    rng = np.random.default_rng(seed)
    pairs = _simulate_pairs(local, 10.0, row["insert_mean"], row["quality_profile"], rng, "major")
    alternate = None
    if row["sample_type"] == "two_strain":
        alternate, _ = _construct_alternate(local, motif_bases, row["copies"], row["topology"])
        pairs += _simulate_pairs(
            alternate, row["alternate_depth"], row["insert_mean"],
            row["quality_profile"], rng, "alternate",
        )
    pairs = _opaque_shuffle(pairs, rng)
    if row["sample_type"] == "systematic_error":
        pairs = _systematic_cycle_errors(pairs, rng)
    elif row["sample_type"] == "chimera":
        pairs = _heterogeneous_chimeras(pairs, rng)
    return pairs, alternate


def _pairs_sha256(pairs: list[PairObservation]) -> str:
    payload = "\n".join(
        "\t".join((pair.pair_id, pair.r1, pair.r2, pair.q1, pair.q2)) for pair in pairs
    )
    return text_sha256(payload)


def _run_cell(row: dict, local: str, motif_bases: int) -> dict:
    started = time.perf_counter()
    pairs, alternate = _materialize_cell(row, local, motif_bases)
    truth = alternate[PATH_START:PATH_END] if alternate else None
    visible = observability(pairs, truth, 21) if truth else None
    frontier = rank_sphere_path_frontier(
        pairs,
        local[PATH_START : PATH_START + 20],
        local[PATH_END - 20 : PATH_END],
        _residual_config(),
        _corridor_config(row["insert_mean"]),
    )
    major = frontier.get("major_path")
    frontier_rows = frontier.get("rows", [])
    if major and frontier_rows:
        flank_config = FragmentLikelihoodConfig(
            mapping_kmer=21, minimum_mapping_kmers=3, scoring_flank_bases=80
        )
        left, right = _common_scoring_flanks(
            _unlinked_mates(pairs),
            [major, *(item["sequence"] for item in frontier_rows)],
            flank_config,
        )
        block = score_residual_path_blocks(
            pairs, major, frontier_rows, left, right, _block_config(row["insert_mean"])
        )
    else:
        block = {
            "status": "non_identifiable", "reason": "empty_sphere_frontier",
            "rows": [], "reference_candidate_count": 0,
        }
    output = {
        **row,
        "pair_count": len(pairs),
        "pair_multiset_sha256": _pairs_sha256(pairs),
        "all_truth_edges_observed": visible["all_truth_edges_observed"] if visible else None,
        "truth_edge_observable_fraction": visible["truth_edge_observable_fraction"] if visible else None,
        "frontier_paths": len(frontier_rows),
        "empty_frontier": not bool(frontier_rows),
        "presence_status": block["status"],
        "presence_reason": block.get("reason"),
        "reference_candidate_count": block["reference_candidate_count"],
        "class_status": None,
        "top_set_class_count": None,
        "top_set_member_count": None,
        "truth_in_top_evidence_set": None,
        "representative_is_truth": None,
        "representative_supporting_fragments": None,
        "representative_maximum_fragment_events": None,
        "evidence_mode": None,
    }
    if block["status"] == "h1_added":
        layered = infer_layered_repeat_state(pairs, frontier_rows, major, _repeat_config())
        ranked = rank_block_aware_classes(
            block["rows"], layered["denoised"],
            likelihood_ratio_floor=LIKELIHOOD_RATIO_FLOOR,
        )
        top_hash = ranked["top_evidence_set"]["representative_sequence_sha256"]
        top_block = next(
            item for item in block["rows"]
            if hashlib.sha256(item["sequence"].encode("ascii")).hexdigest() == top_hash
        )
        supporting = top_block.get("supporting_fragments", 0)
        maximum_events = top_block.get("maximum_fragment_events", 0)
        if supporting >= 2 and maximum_events >= 3:
            evidence_mode = "replicated_and_single_coherent"
        elif supporting >= 2:
            evidence_mode = "replicated_only"
        else:
            evidence_mode = "single_coherent_only"
        output.update({
            "class_status": ranked["status"],
            "top_set_class_count": ranked["top_evidence_set"]["class_count"],
            "top_set_member_count": ranked["top_evidence_set"]["member_count"],
            "representative_supporting_fragments": supporting,
            "representative_maximum_fragment_events": maximum_events,
            "evidence_mode": evidence_mode,
        })
        if truth:
            truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest()
            output["truth_in_top_evidence_set"] = (
                truth_hash in ranked["top_evidence_set"]["member_sequence_sha256"]
            )
            output["representative_is_truth"] = top_hash == truth_hash
    output["runtime_seconds"] = time.perf_counter() - started
    return output


def _load_loci(contract: dict) -> dict[str, tuple[str, int]]:
    output = {}
    for panel in contract["panel"]:
        sequence = _load_longest(Path(panel["fasta_path"]))
        if text_sha256(sequence) != panel["longest_contig_sha256"]:
            raise RuntimeError(f"longest contig changed: {panel['accession']}")
        for locus in panel["loci"]:
            local = sequence[locus["contig_start"] : locus["contig_start"] + LOCAL_LENGTH]
            if text_sha256(local) != locus["local_sha256"]:
                raise RuntimeError(f"locus changed: {locus['locus_id']}")
            output[locus["locus_id"]] = (local, locus["motif_bases"])
    return output


def _mean(values: list[float]) -> float:
    return float(np.mean(values)) if values else 0.0


def _aggregate(rows: list[dict], contract: dict) -> tuple[dict, dict]:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    complete = [row for row in positives if row["all_truth_edges_observed"]]
    controls = {
        kind: [row for row in rows if row["sample_type"] == kind]
        for kind in ("no_target", "systematic_error", "chimera")
    }
    by_unit: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in complete:
        by_unit[(row["accession"], row["locus_id"])].append(row)
    unit_rows = []
    for (accession, locus_id), values in sorted(by_unit.items()):
        denominator = len(values)
        unit_rows.append({
            "accession": accession,
            "locus_id": locus_id,
            "complete_cells": denominator,
            "presence_rate": sum(row["presence_status"] == "h1_added" for row in values) / denominator,
            "truth_in_top_set_rate": sum(row["truth_in_top_evidence_set"] is True for row in values) / denominator,
            "exact_representative_rate": sum(row["representative_is_truth"] is True for row in values) / denominator,
        })
    by_genome = defaultdict(list)
    for row in unit_rows:
        by_genome[row["accession"]].append(row["exact_representative_rate"])
    h1_complete = [row for row in complete if row["presence_status"] == "h1_added"]
    widths = [row["top_set_member_count"] for row in h1_complete]
    false_unique = {
        kind: sum(
            row["presence_status"] == "h1_added" and row["class_status"] == "resolved"
            for row in values
        )
        for kind, values in controls.items()
    }
    metrics = {
        "positive_cells": len(positives),
        "complete_observable_cells": len(complete),
        "complete_genome_loci": len(unit_rows),
        "unit_macro_presence": _mean([row["presence_rate"] for row in unit_rows]),
        "unit_macro_truth_in_top_set": _mean([row["truth_in_top_set_rate"] for row in unit_rows]),
        "unit_macro_exact_representative": _mean([row["exact_representative_rate"] for row in unit_rows]),
        "per_genome_exact_representative": {
            accession: _mean(values) for accession, values in sorted(by_genome.items())
        },
        "natural_presence_rate": sum(row["presence_status"] == "h1_added" for row in positives) / len(positives),
        "natural_truth_in_top_set_rate": sum(row["truth_in_top_evidence_set"] is True for row in positives) / len(positives),
        "natural_exact_representative_rate": sum(row["representative_is_truth"] is True for row in positives) / len(positives),
        "no_target_cells": len(controls["no_target"]),
        "no_target_h1": sum(row["presence_status"] == "h1_added" for row in controls["no_target"]),
        "no_target_h1_rate": sum(row["presence_status"] == "h1_added" for row in controls["no_target"]) / len(controls["no_target"]),
        "systematic_error_cells": len(controls["systematic_error"]),
        "systematic_error_h1": sum(row["presence_status"] == "h1_added" for row in controls["systematic_error"]),
        "systematic_false_unique": false_unique["systematic_error"],
        "chimera_cells": len(controls["chimera"]),
        "chimera_h1": sum(row["presence_status"] == "h1_added" for row in controls["chimera"]),
        "chimera_false_unique": false_unique["chimera"],
        "median_top_set_members": float(np.median(widths)) if widths else math.inf,
        "maximum_top_set_members": max(widths, default=0),
        "resolved_complete_h1": sum(row["class_status"] == "resolved" for row in h1_complete),
        "multi_explanation_complete_h1": sum(row["class_status"] == "multi_explanation" for row in h1_complete),
        "evidence_modes_complete_h1": {
            mode: sum(row["evidence_mode"] == mode for row in h1_complete)
            for mode in ("single_coherent_only", "replicated_only", "replicated_and_single_coherent")
        },
        "empty_frontier_positive": sum(row["empty_frontier"] for row in positives),
        "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
        "runtime_seconds_median": float(np.median([row["runtime_seconds"] for row in rows])),
        "runtime_seconds_maximum": max(row["runtime_seconds"] for row in rows),
    }
    gates = contract["gates"]
    checks = {
        "complete_genome_loci": metrics["complete_genome_loci"] >= gates["minimum_complete_genome_loci"],
        "unit_macro_presence": metrics["unit_macro_presence"] >= gates["minimum_unit_macro_presence"],
        "unit_macro_truth_in_top_set": metrics["unit_macro_truth_in_top_set"] >= gates["minimum_unit_macro_truth_in_top_set"],
        "unit_macro_exact_representative": metrics["unit_macro_exact_representative"] >= gates["minimum_unit_macro_exact_representative"],
        "per_genome_exact_representative": (
            len(metrics["per_genome_exact_representative"]) == len(ACCESSIONS)
            and min(metrics["per_genome_exact_representative"].values())
            >= gates["minimum_per_genome_exact_representative"]
        ),
        "no_target_specificity": metrics["no_target_h1_rate"] <= gates["maximum_no_target_h1_rate"],
        "systematic_false_unique": metrics["systematic_false_unique"] <= gates["maximum_systematic_false_unique"],
        "chimera_false_unique": metrics["chimera_false_unique"] <= gates["maximum_chimera_false_unique"],
        "top_set_width": metrics["median_top_set_members"] <= gates["maximum_median_top_set_members"],
    }
    return {"metrics": metrics, "unit_rows": unit_rows}, checks


def run_validation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4q contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    loci = _load_loci(contract)
    rows = []
    for row in contract["cells"]:
        local, motif_bases = loci[row["locus_id"]]
        rows.append(_run_cell(row, local, motif_bases))
    summary, gates = _aggregate(rows, contract)

    first = contract["cells"][0]
    local, motif_bases = loci[first["locus_id"]]
    repeated = _run_cell(first, local, motif_bases)
    stable_keys = set(repeated) - {"runtime_seconds"}
    deterministic = all(repeated[key] == rows[0][key] for key in stable_keys)
    cross_cutting = {
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "deterministic": deterministic,
        "memory": _peak_rss_gib() <= contract["gates"]["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(
            row["accession"] in set(contract["sealed_reserved_heldout_accessions"])
            for row in rows
        ),
    }
    passed = all(gates.values()) and all(cross_cutting.values())
    payload = {
        "experiment": contract["experiment"],
        "stage": "prospective_fresh_genome_locus_validation",
        "contract_sha256": CONTRACT_SHA256,
        "passed": passed,
        "v21g_design_authorized": passed,
        "reserved_heldout_opened": False,
        "summary": summary,
        "gates": gates,
        "cross_cutting": cross_cutting,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
    }
    VALIDATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--validation", action="store_true")
    arguments = parser.parse_args()
    if arguments.prepare_contract == arguments.validation:
        parser.error("choose exactly one action")
    if arguments.prepare_contract:
        prepare_contract()
    else:
        run_validation()


if __name__ == "__main__":
    main()
