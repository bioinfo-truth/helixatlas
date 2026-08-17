"""Freeze and run V21f4m denoised tandem-repeat state inference."""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import resource
from pathlib import Path

from helixatlas_path import (
    PairObservation,
    RepeatStateConfig,
    collapse_repeat_explanations,
    copy_number_posterior,
    denoise_sphere_frontier,
    find_tandem_repeat,
    rank_sphere_path_frontier,
    repeat_flow_evidence,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f3_pair_constraints import _long_cells
from kmer_sphere_v21f4b_fragment_background_likelihood import (
    TECHNICAL_SEED,
    V21B_CONTRACT,
    V21F3_CONTRACT,
)
from kmer_sphere_v21f4g_shared_path_pilot import NO_TARGET_CELL_IDS, POSITIVE_CELL_IDS
from kmer_sphere_v21f4l_sphere_corridor_inference import (
    CONTRACT as V21F4L_CONTRACT,
    DEVELOPMENT as V21F4L_RESULT,
    _corridor_config,
    _residual_config,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/50"
PREREG = Path("docs/kmer-sphere-v21f4m-repeat-state-preregistration.md")
SOURCE = Path("helixatlas_path/repeat_state.py")
V21F4M_SOURCE = Path("kmer_sphere_v21f4m_repeat_state.py")
CONTRACT = Path("results/kmer_sphere_v21f4m_repeat_state_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4m_repeat_state_development.json")
CONTRACT_SHA256 = "cd97702417950ed3141881631d4e8c5e35d6d1b81802ae0578a31265aff253c9"
SEED = 2026081804


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _config() -> RepeatStateConfig:
    return RepeatStateConfig(
        event_kmer=21,
        minimum_event_fragments=2,
        minimum_error_log_surprisal=6.0,
        fallback_phred=20,
        minimum_motif_bases=2,
        maximum_motif_bases=20,
        minimum_repeat_copies=3,
        minimum_copy_number=2,
        maximum_copy_number=10,
        flow_overdispersion=0.25,
        credible_mass=0.95,
    )


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4m_repeat_state",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "scope": "one fixed tandem positive, matched no-target, and deterministic process controls",
        "experimental_unit": "one source-genome tandem mechanism cell; controls are not biological replicates",
        "fixed_repeat_state_model": _config().__dict__,
        "fixed_v21f4l_corridor": "unchanged V21f4l all-pair inference",
        "process_controls": {
            "singleton_event": "one physical fragment; must collapse",
            "replicated_event": "two physical fragments; must remain distinct",
            "unique_flow": {"boundary_depth": 100.0, "cycle_mass": 3000, "motif_bases": 10, "kmer": 21, "overdispersion": 0.001},
            "partial_flow": {"boundary_depth": 1.0, "cycle_mass": 30, "motif_bases": 10, "kmer": 21, "overdispersion": 1.0},
            "indistinguishable_paths": "two strings share one caller-visible observation signature",
        },
        "gates": {
            "singleton_collapses": True,
            "replicated_event_retained": True,
            "unique_flow_credible_set": [5],
            "partial_flow_contains": 5,
            "partial_flow_minimum_set_size": 2,
            "indistinguishable_class_count": 1,
            "indistinguishable_member_count": 2,
            "tandem_truth_in_frontier": True,
            "tandem_truth_in_top_class": True,
            "tandem_class_compression": True,
            "truth_repeat_motif_bases": 10,
            "truth_repeat_copies": 5,
            "maximum_no_target_reports": 0,
            "zero_reference_candidates": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "caller_input_excludes": [
            "truth_sequence",
            "reference_candidate_sequences",
            "source_label",
            "fragment_start",
            "realized_insert",
            "observability",
            "permutation_or_broken_link_control",
        ],
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(SOURCE): sha256(SOURCE),
            str(V21F4L_CONTRACT): sha256(V21F4L_CONTRACT),
            str(V21F4L_RESULT): sha256(V21F4L_RESULT),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
        },
        "stopping_rule": "mechanism pass authorizes only a separately frozen multi-locus repeat expansion",
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _mutate(sequence: str, position: int) -> str:
    values = list(sequence)
    values[position] = next(base for base in "ACGT" if base != values[position])
    return "".join(values)


def _pair(pair_id: str, sequence: str) -> PairObservation:
    return PairObservation(pair_id, sequence, "", "I" * len(sequence), "")


def _process_controls() -> dict:
    rng = random.Random(SEED)
    center = "".join(rng.choice("ACGT") for _ in range(100))
    singleton = _mutate(center, 40)
    replicated = _mutate(center, 70)
    rows = [
        {"sequence": center, "edge_score": 10.0, "paired_rank": 3, "paired_score_posterior": 0.2},
        {"sequence": singleton, "edge_score": 9.0, "paired_rank": 1, "paired_score_posterior": 0.4},
        {"sequence": replicated, "edge_score": 8.0, "paired_rank": 2, "paired_score_posterior": 0.4},
    ]
    denoised = denoise_sphere_frontier(
        [_pair("singleton:1", singleton), _pair("replicated:1", replicated), _pair("replicated:2", replicated)],
        rows,
        _config(),
    )
    by_hash = {
        member["raw_sequence_sha256"]: member
        for group in denoised["classes"]
        for member in group["members"]
    }
    unique = copy_number_posterior(
        100.0, 3000, 10, 21,
        RepeatStateConfig(flow_overdispersion=0.001),
    )
    partial = copy_number_posterior(
        1.0, 30, 10, 21,
        RepeatStateConfig(flow_overdispersion=1.0),
    )
    common = {
        "entry": "ENTRY",
        "exit": "EXIT",
        "repeat_family": "ACGT",
        "credible_copy_numbers": [4, 5, 6],
        "denoised_event_signature": ["repeat-present"],
        "length_evidence_signature": ["unspanned"],
    }
    indistinguishable = collapse_repeat_explanations([
        {**common, "sequence": "AAAACGTACGTCCCC", "posterior": 0.55},
        {**common, "sequence": "AAAACGTACGTGGGG", "posterior": 0.45},
    ])
    singleton_row = by_hash[hashlib.sha256(singleton.encode("ascii")).hexdigest()]
    replicated_row = by_hash[hashlib.sha256(replicated.encode("ascii")).hexdigest()]
    return {
        "singleton_collapses": singleton_row["denoised_sequence"] == center and singleton_row["retained_events"] == 0,
        "replicated_event_retained": replicated_row["denoised_sequence"] == replicated and replicated_row["retained_events"] == 1,
        "denoised_class_count": denoised["class_count"],
        "unique_flow": unique,
        "partial_flow": partial,
        "indistinguishable": indistinguishable,
    }


def _load_tandem_cells() -> list[dict]:
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f3 = json.loads(V21F3_CONTRACT.read_text())
    wanted = set(POSITIVE_CELL_IDS + NO_TARGET_CELL_IDS)
    return [
        row for row in _long_cells(v21f3, v21b)
        if row["technical_seed"] == TECHNICAL_SEED
        and row["cell_id"] in wanted
        and row["context"] == "tandem_repeat"
    ]


def _run_cell(cell: dict) -> dict:
    result = rank_sphere_path_frontier(
        cell["pairs"], cell["entrance"], cell["exit"],
        _residual_config(), _corridor_config(cell),
    )
    presence = result.get("presence_status", result["status"])
    reported = presence == "h1_added" and bool(result.get("rows"))
    output = {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "sample_type": cell["sample_type"],
        "presence_status": presence,
        "reported": reported,
        "reference_candidate_count": result.get("reference_candidate_count", 0),
        "raw_path_count": result.get("path_count", 0),
    }
    if not reported:
        return output
    denoised = denoise_sphere_frontier(cell["pairs"], result["rows"], _config())
    top = denoised["classes"][0]
    flow = repeat_flow_evidence(
        cell["pairs"], top["representative_sequence"], result["major_path"], _config()
    )
    truth = cell["truth_path"] if cell["sample_type"] == "two_strain" else None
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None
    truth_row = next((row for row in result["rows"] if row["sequence"] == truth), None)
    truth_class = next(
        (group for group in denoised["classes"] if truth_hash in group["member_sequence_sha256"]),
        None,
    )
    repeat_truth = find_tandem_repeat(truth, _config()) if truth else None
    output.update({
        "truth_in_frontier": truth_row is not None if truth else None,
        "raw_truth_paired_rank": truth_row.get("paired_rank") if truth_row else None,
        "denoised_class_count": denoised["class_count"],
        "top_class_member_count": top["member_count"],
        "top_class_posterior_mass": top["posterior_mass"],
        "top_class_contains_truth": truth_hash in top["member_sequence_sha256"] if truth else None,
        "truth_class_rank": truth_class["rank"] if truth_class else None,
        "top_class_rejected_events": sum(member["rejected_events"] for member in top["members"]),
        "top_class_retained_events": sum(member["retained_events"] for member in top["members"]),
        "truth_repeat": repeat_truth,
        "flow": flow,
    })
    return output


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4m contract changed")
    contract = json.loads(CONTRACT.read_text())
    controls = _process_controls()
    rows = [_run_cell(cell) for cell in sorted(_load_tandem_cells(), key=lambda row: row["cell_id"])]
    repeated_controls = _process_controls()
    repeated_rows = [_run_cell(cell) for cell in sorted(_load_tandem_cells(), key=lambda row: row["cell_id"])]
    positive = next(row for row in rows if row["sample_type"] == "two_strain")
    null = next(row for row in rows if row["sample_type"] == "no_target")
    gates = contract["gates"]
    checks = {
        "singleton_collapses": controls["singleton_collapses"] is gates["singleton_collapses"],
        "replicated_event_retained": controls["replicated_event_retained"] is gates["replicated_event_retained"],
        "unique_flow": controls["unique_flow"]["credible_copy_numbers"] == gates["unique_flow_credible_set"],
        "partial_flow": gates["partial_flow_contains"] in controls["partial_flow"]["credible_copy_numbers"] and len(controls["partial_flow"]["credible_copy_numbers"]) >= gates["partial_flow_minimum_set_size"],
        "indistinguishable_class": controls["indistinguishable"]["class_count"] == gates["indistinguishable_class_count"] and controls["indistinguishable"]["classes"][0]["member_count"] == gates["indistinguishable_member_count"],
        "tandem_truth_in_frontier": positive["truth_in_frontier"] is gates["tandem_truth_in_frontier"],
        "tandem_truth_in_top_class": positive["top_class_contains_truth"] is gates["tandem_truth_in_top_class"],
        "tandem_class_compression": positive["denoised_class_count"] < positive["raw_path_count"],
        "truth_repeat_family": positive["truth_repeat"]["motif_bases"] == gates["truth_repeat_motif_bases"] and positive["truth_repeat"]["copies"] == gates["truth_repeat_copies"],
        "no_target_reports": int(null["reported"]) <= gates["maximum_no_target_reports"],
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "deterministic": controls == repeated_controls and rows == repeated_rows,
        "memory": _peak_rss_gib() <= gates["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": CONTRACT_SHA256,
        "development_only": True,
        "reserved_heldout_opened": False,
        "controls": controls,
        "rows": rows,
        "gates": checks,
        "passed": all(checks.values()),
        "multi_locus_expansion_authorized": all(checks.values()),
        "peak_rss_gib": _peak_rss_gib(),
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
