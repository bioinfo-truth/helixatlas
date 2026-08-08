"""V17 two-stage robustness-envelope validation for sparse_o8_t8_c050."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import _write_json, file_sha256, load_fasta
from kmer_sphere_v7_neighborhood_audit import TARGETS, _peak_rss_gb
from kmer_sphere_v8_read_validation import (
    BACKGROUND_ACCESSION,
    _assembly_marker_occurrences,
    _marker_index,
    phased_start_mass,
)
from kmer_sphere_v8b_aggregation import candidate_calls, evidence_metrics
from kmer_sphere_v15b_flank_continuity import BASELINE_SENTINEL, V14_SIGNATURES_PATH, V7_PANEL_PATH


SEED = 20260808
V14_CONTRACT_PATH = Path("results/kmer_sphere_v14_genome_holdout_contract.json")
V16_RESULT_PATH = Path("results/kmer_sphere_v16_unselected_genome_validation.json")
CONTRACT_PATH = Path("results/kmer_sphere_v17_robustness_contract.json")
DEVELOPMENT_PATH = Path("results/kmer_sphere_v17_robustness_development.json.gz")
SELECTION_PATH = Path("results/kmer_sphere_v17_envelope_selection.json")
RESULT_PATH = Path("results/kmer_sphere_v17_robustness_validation.json.gz")
SUMMARY_PATH = Path("results/kmer_sphere_v17_robustness_summary.json")
FIGURE_PATH = Path("results/kmer_sphere_v17_robustness_summary.png")
PREREGISTRATION = "docs/kmer-sphere-v17-robustness-envelope-preregistration.md"

DEPTHS = (0.1, 0.25, 0.5, 1.0)
ERROR_RATES = (0.002, 0.01, 0.02)
INSERT_SIZES = (250, 350, 500)
CONTEXTS = ("outside_background", "opposite_neighborhood_10x")
TECHNICAL_SEEDS = 8
READ_LENGTH = 150
TOTAL_BACKGROUND_COVERAGE = 10.0
MAX_RSS_GB = 16.0

DEVELOPMENT_POSITIVES = {
    "HDE04": ("GCF_026095235.1", "GCF_902399905.1"),
    "HDE06": ("GCF_019127575.1", "GCF_016803185.1"),
}
HELDOUT_POSITIVES = {
    "HDE04": (
        "GCF_002224675.1", "GCF_054890165.1", "GCF_024329925.1",
        "GCF_027664145.1", "GCF_050314935.1", "GCF_052117545.1",
    ),
    "HDE06": ("GCF_016803255.1", "GCF_051861805.1"),
}
DEVELOPMENT_NEGATIVES = (
    "GCF_003459305.1", "GCF_003467935.1", "GCF_019127365.1", "GCF_026015505.1",
)
HELDOUT_NEGATIVES = (
    "GCF_003463005.1", "GCF_009494395.1", "GCF_019249755.2", "GCF_036938395.1",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--refresh-contract", action="store_true")
    parser.add_argument("--development-only", action="store_true")
    return parser.parse_args()


def _read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def _write_json_gz(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", compresslevel=9) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _source_paths() -> dict[str, Path]:
    return {
        "v7_panel_sha256": V7_PANEL_PATH,
        "v14_contract_sha256": V14_CONTRACT_PATH,
        "v14_signatures_sha256": V14_SIGNATURES_PATH,
        "v16_result_sha256": V16_RESULT_PATH,
    }


def _candidate_envelopes() -> list[dict]:
    rows = []
    for minimum_depth, maximum_error, broad_insert in itertools.product(
        (0.25, 0.5, 1.0), ERROR_RATES, (False, True)
    ):
        inserts = list(INSERT_SIZES if broad_insert else (350,))
        candidate_id = f"d{minimum_depth:g}_e{maximum_error:g}_{'i250_500' if broad_insert else 'i350'}"
        cells = sum(depth >= minimum_depth for depth in DEPTHS) * sum(error <= maximum_error for error in ERROR_RATES) * len(inserts) * len(CONTEXTS)
        rows.append(
            {
                "candidate_id": candidate_id,
                "minimum_depth": minimum_depth,
                "maximum_error_rate": maximum_error,
                "insert_sizes": inserts,
                "read_length": READ_LENGTH,
                "contexts": list(CONTEXTS),
                "factor_cells": cells,
            }
        )
    return rows


def _partition_map() -> dict[str, tuple[str, str | None]]:
    output = {}
    for partition, positives, negatives in (
        ("development", DEVELOPMENT_POSITIVES, DEVELOPMENT_NEGATIVES),
        ("heldout", HELDOUT_POSITIVES, HELDOUT_NEGATIVES),
    ):
        for label, accessions in positives.items():
            for accession in accessions:
                output[accession] = (partition, label)
        for accession in negatives:
            output[accession] = (partition, None)
    return output


def _design_rows(v14: dict) -> list[dict]:
    folds = {row["test_accession"]: row for row in v14["folds"]}
    target_by_label = {label: accession for accession, label in TARGETS.items()}
    rows = []
    for accession, (partition, label) in _partition_map().items():
        fold = folds[accession]
        if label is not None:
            opposite = "HDE06" if label == "HDE04" else "HDE04"
            for depth, error, insert, context, replicate in itertools.product(
                DEPTHS, ERROR_RATES, INSERT_SIZES, CONTEXTS, range(TECHNICAL_SEEDS)
            ):
                components = [{"accession": accession, "coverage": depth}]
                if context == "outside_background":
                    components.append({"accession": BACKGROUND_ACCESSION, "coverage": TOTAL_BACKGROUND_COVERAGE - depth})
                else:
                    components.append({"accession": target_by_label[opposite], "coverage": TOTAL_BACKGROUND_COVERAGE})
                library_id = f"{fold['fold_id']}__d{depth:g}__e{error:g}__i{insert}__{context}__r{replicate}"
                rows.append(
                    {
                        "library_id": library_id,
                        "fold_id": fold["fold_id"],
                        "partition": partition,
                        "category": "positive_holdout",
                        "test_accession": accession,
                        "truth_label": label,
                        "target_depth": depth,
                        "error_rate": error,
                        "insert_size": insert,
                        "read_length": READ_LENGTH,
                        "context": context,
                        "technical_replicate": replicate,
                        "seed": _stable_seed(f"library:{library_id}"),
                        "components": components,
                    }
                )
        else:
            for error, insert, replicate in itertools.product(ERROR_RATES, INSERT_SIZES, range(TECHNICAL_SEEDS)):
                library_id = f"{fold['fold_id']}__negative10x__e{error:g}__i{insert}__r{replicate}"
                rows.append(
                    {
                        "library_id": library_id,
                        "fold_id": fold["fold_id"],
                        "partition": partition,
                        "category": "strict_negative_holdout",
                        "test_accession": accession,
                        "truth_label": None,
                        "target_depth": 0.0,
                        "error_rate": error,
                        "insert_size": insert,
                        "read_length": READ_LENGTH,
                        "context": "strict_negative_10x",
                        "technical_replicate": replicate,
                        "seed": _stable_seed(f"library:{library_id}"),
                        "components": [{"accession": accession, "coverage": 10.0}],
                    }
                )
    rows.sort(key=lambda row: (_stable_seed(f"run:{row['library_id']}"), row["library_id"]))
    for order, row in enumerate(rows):
        row["run_order"] = order
    return rows


def prepare_contract(path: Path = CONTRACT_PATH, refresh: bool = False) -> dict:
    if path.exists() and not refresh:
        return json.loads(path.read_text())
    v14 = json.loads(V14_CONTRACT_PATH.read_text())
    signatures = _read_json_gz(V14_SIGNATURES_PATH)
    designs = _design_rows(v14)
    leakage = []
    for accession, (partition, label) in _partition_map().items():
        fold_id = next(row["fold_id"] for row in v14["folds"] if row["test_accession"] == accession)
        leakage.append(
            {
                "accession": accession,
                "partition": partition,
                "truth_label": label,
                "fold_id": fold_id,
                "excluded_from_signatures": accession in set(signatures["folds"][fold_id]["excluded_accessions"]),
            }
        )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v17_robustness_envelope",
        "status": "frozen_before_v17_development_simulation",
        "issue": "https://github.com/bioinfo-truth/helixatlas/issues/5",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {key: file_sha256(value) for key, value in _source_paths().items()},
        "experimental_unit": "genome; factor cells, contexts and Poisson seeds are nested technical measurements",
        "caller": BASELINE_SENTINEL,
        "factors": {
            "target_depths": list(DEPTHS),
            "error_rates": list(ERROR_RATES),
            "insert_sizes": list(INSERT_SIZES),
            "contexts": list(CONTEXTS),
            "technical_seeds": TECHNICAL_SEEDS,
            "read_length": READ_LENGTH,
            "unsupported_read_lengths": "all values other than paired PE150",
        },
        "split": {
            "development_positives": {key: list(value) for key, value in DEVELOPMENT_POSITIVES.items()},
            "heldout_positives": {key: list(value) for key, value in HELDOUT_POSITIVES.items()},
            "development_negatives": list(DEVELOPMENT_NEGATIVES),
            "heldout_negatives": list(HELDOUT_NEGATIVES),
        },
        "selection": {
            "minimum_seed_calls_per_genome_cell": 6,
            "maximum_development_negative_calls": 0,
            "primary": "largest eligible frozen factor-cell envelope",
            "tie_break": ["lower minimum depth", "higher maximum error", "broader insert set", "candidate_id"],
        },
        "heldout_gates": {
            "failed_positive_genome_cells_inside_envelope": 0,
            "negative_calls_inside_envelope": 0,
            "leakage_violations": 0,
            "maximum_peak_rss_gb": MAX_RSS_GB,
        },
        "candidate_envelopes": _candidate_envelopes(),
        "leakage_audit": leakage,
        "libraries": designs,
    }
    _write_json(path, payload)
    return payload


def _verify_contract(contract: dict) -> None:
    if contract["status"] != "frozen_before_v17_development_simulation":
        raise RuntimeError("V17 contract is not frozen")
    for key, path in _source_paths().items():
        if contract["source_artifacts"][key] != file_sha256(path):
            raise RuntimeError(f"V17 frozen source changed: {path}")


def _profile_conditions(row: dict, branch_index: tuple) -> dict:
    marker_codes, marker_anchor, marker_island, _ = branch_index
    _, sequences = load_fasta(Path(row["fasta_path"]))
    occurrences = _assembly_marker_occurrences(sequences, marker_codes, marker_anchor, marker_island)
    output = {}
    anchor_count = int(marker_anchor.max()) + 1
    for insert in INSERT_SIZES:
        valid = sum(max(0, len(sequence) - insert + 1) for sequence in sequences)
        for error in ERROR_RATES:
            masses = np.zeros(anchor_count, dtype=float)
            for anchor_index, by_contig in occurrences.items():
                for contig_index, values in by_contig.items():
                    masses[anchor_index] += phased_start_mass(
                        len(sequences[contig_index]), values, error,
                        read_length=READ_LENGTH, insert_length=insert,
                    )
            output[(error, insert)] = (valid, masses)
    return {"genome_bp": sum(map(len, sequences)), "conditions": output}


def _simulate_partition(contract: dict, partition: str) -> list[dict]:
    panel = json.loads(V7_PANEL_PATH.read_text())
    rows_by_accession = {row["accession"]: row for row in panel["assemblies"]}
    signatures = _read_json_gz(V14_SIGNATURES_PATH)
    designs = [row for row in contract["libraries"] if row["partition"] == partition]
    by_fold: dict[str, list[dict]] = defaultdict(list)
    for row in designs:
        by_fold[row["fold_id"]].append(row)
    output = []
    for number, (fold_id, fold_designs) in enumerate(sorted(by_fold.items()), start=1):
        fold_signatures = signatures["folds"][fold_id]["signatures"]
        branch_index = _marker_index({"signatures": fold_signatures})
        _, _, _, anchor_keys = branch_index
        used = sorted({item["accession"] for row in fold_designs for item in row["components"]})
        profiles = {accession: _profile_conditions(rows_by_accession[accession], branch_index) for accession in used}
        label_indexes = {label: [i for i, key in enumerate(anchor_keys) if key[0] == label] for label in ("HDE04", "HDE06")}
        for design in sorted(fold_designs, key=lambda row: row["run_order"]):
            rng = np.random.default_rng(design["seed"])
            counts = np.zeros(len(anchor_keys), dtype=np.int32)
            fragments = 0
            key = (float(design["error_rate"]), int(design["insert_size"]))
            for component in design["components"]:
                profile = profiles[component["accession"]]
                number_fragments = round(float(component["coverage"]) * profile["genome_bp"] / (2 * READ_LENGTH))
                valid, masses = profile["conditions"][key]
                counts += rng.poisson(number_fragments * masses / max(1, valid))
                fragments += number_fragments
            metrics = {label: evidence_metrics(counts[indexes]) for label, indexes in label_indexes.items()}
            output.append(
                {
                    **{key: design[key] for key in ("library_id", "fold_id", "partition", "category", "test_accession", "truth_label", "target_depth", "error_rate", "insert_size", "read_length", "context", "technical_replicate", "run_order")},
                    "calls": candidate_calls(metrics, contract["caller"]),
                    "total_fragments": fragments,
                    "target_metrics": metrics,
                }
            )
        print(f"[V17 {partition} fold {number:02d}/{len(by_fold)}] {fold_id}", flush=True)
    output.sort(key=lambda row: row["run_order"])
    return output


def _inside(row: dict, candidate: dict) -> bool:
    if row["category"] == "positive_holdout":
        return (
            float(row["target_depth"]) >= float(candidate["minimum_depth"])
            and float(row["error_rate"]) <= float(candidate["maximum_error_rate"])
            and int(row["insert_size"]) in candidate["insert_sizes"]
            and row["context"] in candidate["contexts"]
        )
    return float(row["error_rate"]) <= float(candidate["maximum_error_rate"]) and int(row["insert_size"]) in candidate["insert_sizes"]


def _candidate_outcome(rows: list[dict], candidate: dict, minimum_seed_calls: int) -> dict:
    positives = [row for row in rows if row["category"] == "positive_holdout" and _inside(row, candidate)]
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for row in positives:
        groups[(row["test_accession"], row["target_depth"], row["error_rate"], row["insert_size"], row["context"])].append(row)
    failed = []
    for key, values in groups.items():
        calls = sum(row["truth_label"] in row["calls"] for row in values)
        if calls < minimum_seed_calls:
            failed.append({"cell": list(key), "calls": calls, "seeds": len(values)})
    negatives = [row for row in rows if row["category"] == "strict_negative_holdout" and _inside(row, candidate)]
    negative_calls = sum(len(row["calls"]) for row in negatives)
    return {
        "candidate_id": candidate["candidate_id"],
        "positive_genome_cells": len(groups),
        "failed_positive_genome_cells": len(failed),
        "failed_cells": failed,
        "negative_libraries": len(negatives),
        "negative_calls": negative_calls,
        "eligible": bool(groups) and not failed and negative_calls == 0,
    }


def run_development(contract_path: Path = CONTRACT_PATH) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    _verify_contract(contract)
    rows = _simulate_partition(contract, "development")
    outcomes = [_candidate_outcome(rows, candidate, contract["selection"]["minimum_seed_calls_per_genome_cell"]) for candidate in contract["candidate_envelopes"]]
    eligible = [row for row in outcomes if row["eligible"]]
    if not eligible:
        raise RuntimeError("No V17 candidate envelope passes development")
    candidates = {row["candidate_id"]: row for row in contract["candidate_envelopes"]}
    selected_outcome = max(
        eligible,
        key=lambda row: (
            candidates[row["candidate_id"]]["factor_cells"],
            -candidates[row["candidate_id"]]["minimum_depth"],
            candidates[row["candidate_id"]]["maximum_error_rate"],
            len(candidates[row["candidate_id"]]["insert_sizes"]),
            row["candidate_id"],
        ),
    )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v17_robustness_development",
        "status": "complete_before_heldout_simulation",
        "contract_sha256": file_sha256(contract_path),
        "libraries": rows,
        "candidate_outcomes": outcomes,
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb()},
    }
    _write_json_gz(DEVELOPMENT_PATH, payload)
    selection = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v17_envelope_selection",
        "status": "locked_before_heldout_simulation",
        "contract_sha256": file_sha256(contract_path),
        "development_sha256": file_sha256(DEVELOPMENT_PATH),
        "selected_envelope": candidates[selected_outcome["candidate_id"]],
        "selected_development_outcome": selected_outcome,
    }
    _write_json(SELECTION_PATH, selection)
    print(json.dumps(selection, indent=2))
    return payload


def _stress_matrix(rows: list[dict]) -> list[dict]:
    output = []
    positives = [row for row in rows if row["category"] == "positive_holdout"]
    for depth, error, insert in itertools.product(DEPTHS, ERROR_RATES, INSERT_SIZES):
        chosen = [row for row in positives if row["target_depth"] == depth and row["error_rate"] == error and row["insert_size"] == insert]
        groups: dict[str, list[dict]] = defaultdict(list)
        for row in chosen:
            groups[row["test_accession"]].append(row)
        successes = sum(sum(row["truth_label"] in row["calls"] for row in values) >= 12 for values in groups.values())
        output.append({"target_depth": depth, "error_rate": error, "insert_size": insert, "genome_successes": successes, "genomes": len(groups), "success_fraction": successes / len(groups) if groups else 0.0})
    return output


def _plot(summary: dict, path: Path) -> None:
    matrix = summary["heldout_stress_matrix"]
    figure, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))
    for index, insert in enumerate(INSERT_SIZES):
        chosen = [row for row in matrix if row["insert_size"] == insert and row["error_rate"] == 0.002]
        axes[0].plot([row["target_depth"] for row in chosen], [row["success_fraction"] for row in chosen], marker="o", label=f"insert {insert}")
    axes[0].set(xlabel="target depth (x)", ylabel="heldout genome success", ylim=(-0.05, 1.05), title="Standard-error depth boundary")
    axes[0].legend(frameon=False)
    selected = summary["selected_envelope"]
    heat = np.zeros((len(ERROR_RATES), len(DEPTHS)))
    for i, error in enumerate(ERROR_RATES):
        for j, depth in enumerate(DEPTHS):
            chosen = [row for row in matrix if row["insert_size"] == 350 and row["error_rate"] == error and row["target_depth"] == depth]
            heat[i, j] = chosen[0]["success_fraction"]
    image = axes[1].imshow(heat, vmin=0, vmax=1, cmap="viridis", aspect="auto")
    axes[1].set_xticks(range(len(DEPTHS)), [f"{x:g}x" for x in DEPTHS])
    axes[1].set_yticks(range(len(ERROR_RATES)), [f"{100*x:g}%" for x in ERROR_RATES])
    axes[1].set(xlabel="depth", ylabel="substitution error", title="Insert 350 heldout success")
    figure.colorbar(image, ax=axes[1], fraction=0.046)
    gates = summary["heldout_gates"]
    axes[2].bar(["positive\ncells", "negative\ncalls", "leakage", "RSS"], [int(row["pass"]) for row in gates.values()], color=["#4c956c" if row["pass"] else "#c45230" for row in gates.values()])
    axes[2].set(ylim=(0, 1.15), yticks=[0, 1], yticklabels=["fail", "pass"], title=f"Selected {selected['candidate_id']}")
    figure.suptitle("V17 frozen production-caller robustness envelope")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run_heldout(contract_path: Path = CONTRACT_PATH) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    _verify_contract(contract)
    selection = json.loads(SELECTION_PATH.read_text())
    if selection["status"] != "locked_before_heldout_simulation" or selection["contract_sha256"] != file_sha256(contract_path) or selection["development_sha256"] != file_sha256(DEVELOPMENT_PATH):
        raise RuntimeError("V17 selection is not frozen against development")
    rows = _simulate_partition(contract, "heldout")
    selected = selection["selected_envelope"]
    outcome = _candidate_outcome(rows, selected, contract["selection"]["minimum_seed_calls_per_genome_cell"])
    peak = max(_peak_rss_gb(), _read_json_gz(DEVELOPMENT_PATH)["resource"]["peak_rss_gb"])
    values = {
        "failed_positive_genome_cells_inside_envelope": outcome["failed_positive_genome_cells"],
        "negative_calls_inside_envelope": outcome["negative_calls"],
        "leakage_violations": sum(not row["excluded_from_signatures"] for row in contract["leakage_audit"]),
    }
    gates = {key: {"value": value, "threshold": contract["heldout_gates"][key], "pass": value == contract["heldout_gates"][key]} for key, value in values.items()}
    gates["peak_rss_gb"] = {"value": peak, "threshold": MAX_RSS_GB, "pass": peak < MAX_RSS_GB}
    confirmed = all(row["pass"] for row in gates.values())
    summary = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v17_robustness_summary",
        "status": "complete",
        "contract_sha256": file_sha256(contract_path),
        "development_sha256": file_sha256(DEVELOPMENT_PATH),
        "selection_sha256": file_sha256(SELECTION_PATH),
        "selected_envelope": selected,
        "development_outcome": selection["selected_development_outcome"],
        "heldout_outcome": outcome,
        "heldout_gates": gates,
        "envelope_confirmed": confirmed,
        "heldout_stress_matrix": _stress_matrix(rows),
        "production_contract": {
            "caller_id": "sparse_o8_t8_c050",
            "read_length": READ_LENGTH,
            "minimum_target_depth": selected["minimum_depth"] if confirmed else None,
            "maximum_substitution_error": selected["maximum_error_rate"] if confirmed else None,
            "supported_insert_sizes": selected["insert_sizes"] if confirmed else [],
            "supported_contexts": selected["contexts"] if confirmed else [],
            "outside_envelope_action": "abstain_unsupported",
        },
        "decision": {
            "robustness_envelope_confirmed": confirmed,
            "advance_to_blind_validation": confirmed,
            "caller_changed": False,
        },
    }
    result = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v17_robustness_heldout",
        "status": "complete",
        "contract_sha256": file_sha256(contract_path),
        "selection_sha256": file_sha256(SELECTION_PATH),
        "summary": summary,
        "libraries": rows,
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": peak},
    }
    _write_json_gz(RESULT_PATH, result)
    _write_json(SUMMARY_PATH, summary)
    _plot(summary, FIGURE_PATH)
    print(json.dumps({"selected": selected["candidate_id"], "confirmed": confirmed, "heldout_failed_cells": outcome["failed_positive_genome_cells"], "negative_calls": outcome["negative_calls"]}, indent=2))
    return result


def main() -> None:
    args = parse_args()
    if args.prepare_contract:
        prepare_contract(CONTRACT_PATH, args.refresh_contract)
    elif args.development_only:
        run_development()
    else:
        run_heldout()


if __name__ == "__main__":
    main()
