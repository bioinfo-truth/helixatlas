"""Develop, freeze, and confirm V21f5c raw-cycle error likelihood."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from helixatlas_path import PairObservation
from kmer_sphere_v21b_observable_benchmark import sha256
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f4v_adaptive_history_certificate as v
import kmer_sphere_v21f5b_fragment_error_class as b


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/84"
PREREG = Path("docs/kmer-sphere-v21f5c-cycle-error-likelihood-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f5c_cycle_error_likelihood_development.json")
CONTRACT = Path("results/kmer_sphere_v21f5c_cycle_error_likelihood_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f5c_cycle_error_likelihood_confirmation.json")
CONTRACT_SHA256 = "85685b09f5ba96a76c92c6bbc95e5bc641d87b4422ddb559ec0ce883c4807ecf"
SEED = 2026090201
TECHNICAL_SEEDS = (2026090201, 2026090202)
SYSTEMATIC_CYCLE_STARTS = (25, 65, 105)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["geometry_stratum"],
        row["sample_type"], row.get("copies", "none"),
        row.get("topology", "none"), row.get("alternate_depth", 0),
        row["insert_mean"], row["quality_profile"], row["technical_seed"],
        row.get("systematic_cycle_start", "none"), "v21f5c",
    )
    return ":".join(map(str, values))


def _systematic_cycle_errors(
    pairs: list[PairObservation],
    rng: np.random.Generator,
    cycle_start: int,
) -> list[PairObservation]:
    selected = set(int(value) for value in rng.choice(
        len(pairs), size=max(2, round(len(pairs) * 0.25)), replace=False
    ))
    output = []
    for index, pair in enumerate(pairs):
        r1, r2 = list(pair.r1), list(pair.r2)
        if index in selected:
            for cycle in range(cycle_start, cycle_start + 3):
                if cycle < len(r1):
                    r1[cycle] = q._change_base(r1[cycle])
                if cycle < len(r2):
                    r2[cycle] = q._change_base(r2[cycle])
        output.append(PairObservation(
            pair.pair_id, "".join(r1), "".join(r2), pair.q1, pair.q2
        ))
    return output


def _materialize(row: dict, local: str, motif_bases: int):
    cell_seed = int.from_bytes(
        hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest()[:8], "big"
    )
    rng = np.random.default_rng(cell_seed)
    pairs = q._simulate_pairs(
        local, 10.0, row["insert_mean"], row["quality_profile"], rng, "major"
    )
    alternate = None
    if row["sample_type"] == "two_strain":
        alternate, _ = q._construct_alternate(
            local, motif_bases, row["copies"], row["topology"]
        )
        pairs += q._simulate_pairs(
            alternate, row["alternate_depth"], row["insert_mean"],
            row["quality_profile"], rng, "alternate"
        )
    pairs = q._opaque_shuffle(pairs, rng)
    if row["sample_type"] == "systematic_error":
        pairs = _systematic_cycle_errors(
            pairs, rng, row["systematic_cycle_start"]
        )
    elif row["sample_type"] == "chimera":
        pairs = q._heterogeneous_chimeras(pairs, rng)
    return pairs, alternate


def _cycle_summary(stage: dict) -> dict:
    rows = stage.get("cycle_gain_rows", [])
    fractions = [
        row["maximum_cycle_gain_fraction"] for row in rows
        if row["maximum_cycle_gain_fraction"] is not None
    ]
    eligible = [row for row in rows if row["artifact_eligible"]]
    eligible_fractions = [
        row["maximum_cycle_gain_fraction"] for row in eligible
        if row["maximum_cycle_gain_fraction"] is not None
    ]
    return {
        "old_block_eligible_paths": len(rows),
        "correlated_cycle_error_paths": stage.get("correlated_cycle_error_paths", 0),
        "maximum_cycle_gain_fraction": max(fractions, default=None),
        "minimum_cycle_gain_fraction": min(fractions, default=None),
        "maximum_eligible_cycle_gain_fraction": max(eligible_fractions, default=None),
        "cycle_gain_rows": rows,
    }


def _run_cell(row: dict, local: str, motif_bases: int, materializer=None) -> dict:
    pairs, alternate = (materializer or _materialize)(row, local, motif_bases)
    stage = v._run_stage(pairs, local, row["insert_mean"], histories=3)
    full = b._run_pairs(row, local, pairs, alternate)
    truth = alternate[b.PATH_START:b.PATH_END] if alternate else None
    truth_evidence = (
        v._truth_evidence(pairs, local, truth, row["insert_mean"])
        if truth else None
    )
    return {
        **row,
        "pair_count": len(pairs),
        "pair_multiset_sha256": q._pairs_sha256(pairs),
        "presence_status": stage["artifact_presence_status"],
        "presence_reason": stage["artifact_presence_reason"],
        "presence_observable": (
            truth_evidence["presence_observable"] if truth_evidence else None
        ),
        "path_observable": truth_evidence["path_observable"] if truth_evidence else None,
        "call_status": full["call_status"],
        "h1_emitted": full["h1_emitted"],
        "unique_identity_emitted": full["unique_identity_emitted"],
        "truth_reported": full["truth_reported"],
        "unique_identity_is_truth": full["unique_identity_is_truth"],
        "identity_leaked_without_presence": full["identity_leaked_without_presence"],
        "resource_bound_exceeded": full["resource_bound_exceeded"],
        "reference_candidate_count": full["reference_candidate_count"],
        **_cycle_summary(stage),
    }


def run_development() -> dict:
    contract = json.loads(b.CONTRACT.read_text())
    previous = {
        row["cell_id"]: row for row in json.loads(b.CONFIRMATION.read_text())["rows"]
    }
    loci = q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = b._materialize(source, local, motif_bases)
        result = _run_cell(
            source, local, motif_bases,
            materializer=lambda _row, _local, _motif, p=pairs, a=alternate: (p, a),
        )
        old = previous[source["cell_id"]]
        result["pair_multiset_replayed"] = (
            result["pair_multiset_sha256"] == old["pair_multiset_sha256"]
        )
        result["prior_presence_status"] = old["presence_status"]
        result["prior_h1_emitted"] = old["h1_emitted"]
        result["prior_truth_reported"] = old["truth_reported"]
        result["prior_identity_observable"] = old["identity_observable"]
        rows.append(result)
    targeted_positive = [
        row for row in rows
        if row["sample_type"] == "two_strain"
        and row["prior_identity_observable"]
        and row["prior_h1_emitted"]
    ]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    failed_control = [
        row for row in controls
        if row["prior_h1_emitted"] and row["sample_type"] == "systematic_error"
    ]
    summary = {
        "cells": len(rows),
        "targeted_positive": len(targeted_positive),
        "targeted_positive_h1_retained": sum(row["h1_emitted"] for row in targeted_positive),
        "targeted_positive_truth_retained": sum(
            row["truth_reported"] is True for row in targeted_positive
        ),
        "failed_systematic_controls": len(failed_control),
        "failed_systematic_controls_suppressed": sum(
            not row["h1_emitted"] for row in failed_control
        ),
        "control_h1": sum(row["h1_emitted"] for row in controls),
        "control_unique": sum(row["unique_identity_emitted"] for row in controls),
        "targeted_positive_maximum_cycle_gain_fraction": max(
            row["maximum_cycle_gain_fraction"] or 0.0 for row in targeted_positive
        ),
        "failed_control_minimum_cycle_gain_fraction": min(
            row["minimum_cycle_gain_fraction"] or 0.0 for row in failed_control
        ),
        "correlated_paths_suppressed": sum(
            row["correlated_cycle_error_paths"] for row in rows
        ),
        "resource_bound_exceeded": sum(row["resource_bound_exceeded"] for row in rows),
        "identity_leaks": sum(row["identity_leaked_without_presence"] for row in rows),
    }
    checks = {
        "exact_pair_replay": all(row["pair_multiset_replayed"] for row in rows),
        "targeted_positive_count": len(targeted_positive) == 8,
        "targeted_positive_h1_retained": (
            summary["targeted_positive_h1_retained"] == len(targeted_positive)
        ),
        "targeted_positive_truth_retained": (
            summary["targeted_positive_truth_retained"] == len(targeted_positive)
        ),
        "failed_control_exercised": len(failed_control) == 1,
        "failed_control_suppressed": (
            summary["failed_systematic_controls_suppressed"] == len(failed_control)
        ),
        "no_control_h1": summary["control_h1"] == 0,
        "no_control_unique": summary["control_unique"] == 0,
        "no_resource_bound": summary["resource_bound_exceeded"] == 0,
        "no_identity_leak": summary["identity_leaks"] == 0,
        "zero_reference_candidates": not any(row["reference_candidate_count"] for row in rows),
    }
    payload = {
        "experiment": "v21f5c_revealed_raw_cycle_likelihood_replay",
        "issue": ISSUE,
        "summary": summary,
        "checks": checks,
        "passed": all(checks.values()),
        "rows": rows,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _fresh_row(accession: str, locus: dict, kind: str, seed: int) -> dict:
    if kind == "two_strain":
        row = {
            "accession": accession, "locus_id": locus["locus_id"],
            "geometry_stratum": locus["geometry_stratum"],
            "sample_type": kind, "copies": 8, "topology": "interrupted",
            "alternate_depth": 2.0, "insert_mean": 220,
            "quality_profile": "constant", "technical_seed": seed,
        }
    else:
        insert, quality = (420, "cycle") if kind == "chimera" else (220, "constant")
        row = {
            "accession": accession, "locus_id": locus["locus_id"],
            "geometry_stratum": locus["geometry_stratum"],
            "sample_type": kind, "insert_mean": insert,
            "quality_profile": quality, "technical_seed": seed,
        }
        if kind == "systematic_error":
            digest = hashlib.sha256(
                f"{accession}:{locus['locus_id']}:{seed}".encode()
            ).digest()
            row["systematic_cycle_start"] = SYSTEMATIC_CYCLE_STARTS[
                int.from_bytes(digest[:2], "big") % len(SYSTEMATIC_CYCLE_STARTS)
            ]
    row["cell_id"] = _cell_id(row)
    return row


def prepare_contract() -> dict:
    development = json.loads(DEVELOPMENT.read_text())
    if not development["passed"]:
        raise RuntimeError("V21f5c development replay failed")
    prior = json.loads(b.CONTRACT.read_text())
    panel = []
    cells = []
    for index, block in enumerate(prior["panel"]):
        stratum = "predicted_high" if index % 2 == 0 else "companion"
        locus = next(
            row for row in block["loci"] if row["geometry_stratum"] == stratum
        )
        panel.append({**block, "loci": [locus]})
        for seed in TECHNICAL_SEEDS:
            cells.extend(
                _fresh_row(block["accession"], locus, kind, seed)
                for kind in ("two_strain", "no_target", "systematic_error", "chimera")
            )
    cells.sort(key=lambda row: hashlib.sha256(
        f"{SEED}:{row['cell_id']}".encode()
    ).digest())
    payload = {
        "schema_version": 1,
        "experiment": "v21f5c_fresh_technical_seed_cycle_error_confirmation",
        "status": "frozen_before_fresh_read_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome-locus; two technical seeds nested",
        "panel": panel,
        "cells": cells,
        "counts": {
            "genome_loci": len(panel),
            **dict(sorted(Counter(row["sample_type"] for row in cells).items())),
        },
        "systematic_error_model": {
            "selected_fragment_fraction": 0.25,
            "window_width": 3,
            "allowed_window_starts": list(SYSTEMATIC_CYCLE_STARTS),
            "cell_specific_window_is_frozen_in_cell_row": True,
            "quality_is_misleadingly_unchanged": True,
        },
        "fixed_caller": {
            "systematic_cycle_window": 3,
            "maximum_systematic_cycle_gain_fraction": 0.5,
            "histories_per_node": 3,
        },
        "gates": {
            "minimum_presence_observable_positives": 4,
            "minimum_observable_positive_h1_coverage": 0.80,
            "minimum_observable_positive_truth_reported": 0.80,
            "minimum_systematic_cells_exercising_cycle_suppression": 1,
            "maximum_systematic_error_h1": 0,
            "maximum_no_target_h1": 0,
            "maximum_chimera_h1": 0,
            "maximum_control_unique": 0,
            "maximum_observable_incorrect_unique": 0,
            "maximum_identity_leaks": 0,
            "maximum_resource_bound_exceeded": 0,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "caller_input_excludes": [
            "truth_sequence", "source_label", "sample_type",
            "systematic_cycle_start", "fragment_start", "realized_insert",
            "observability", "reference_candidate_sequences", "permutation_null",
        ],
        "sealed_reserved_heldout_accessions": prior["sealed_reserved_heldout_accessions"],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/artifact_presence.py": sha256(Path("helixatlas_path/artifact_presence.py")),
            "helixatlas_path/residual_blocks.py": sha256(Path("helixatlas_path/residual_blocks.py")),
            "kmer_sphere_v21f4v_adaptive_history_certificate.py": sha256(Path("kmer_sphere_v21f4v_adaptive_history_certificate.py")),
            str(DEVELOPMENT): sha256(DEVELOPMENT),
        },
        "stopping_rule": "freeze any failed gate without post-outcome repair; V21g remains sealed",
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _summarize(rows: list[dict]) -> dict:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    observable = [row for row in positives if row["presence_observable"]]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    by_kind = defaultdict(list)
    for row in controls:
        by_kind[row["sample_type"]].append(row)
    units = defaultdict(list)
    for row in observable:
        units[(row["accession"], row["locus_id"])].append(row)
    unit_rows = [{
        "accession": key[0], "locus_id": key[1],
        "h1_coverage": sum(row["h1_emitted"] for row in values) / len(values),
        "truth_reported": sum(row["truth_reported"] is True for row in values) / len(values),
    } for key, values in sorted(units.items())]
    return {
        "cells": len(rows),
        "presence_observable_positives": len(observable),
        "evaluable_units": len(unit_rows),
        "observable_positive_h1_coverage": (
            sum(row["h1_emitted"] for row in observable) / len(observable)
            if observable else 0.0
        ),
        "observable_positive_truth_reported": (
            sum(row["truth_reported"] is True for row in observable) / len(observable)
            if observable else 0.0
        ),
        "unit_macro_h1_coverage": (
            sum(row["h1_coverage"] for row in unit_rows) / len(unit_rows)
            if unit_rows else 0.0
        ),
        "unit_macro_truth_reported": (
            sum(row["truth_reported"] for row in unit_rows) / len(unit_rows)
            if unit_rows else 0.0
        ),
        "systematic_cells_exercising_cycle_suppression": sum(
            row["correlated_cycle_error_paths"] > 0 for row in by_kind["systematic_error"]
        ),
        "systematic_error_h1": sum(row["h1_emitted"] for row in by_kind["systematic_error"]),
        "no_target_h1": sum(row["h1_emitted"] for row in by_kind["no_target"]),
        "chimera_h1": sum(row["h1_emitted"] for row in by_kind["chimera"]),
        "control_unique": sum(row["unique_identity_emitted"] for row in controls),
        "observable_incorrect_unique": sum(
            row["unique_identity_emitted"] and row["unique_identity_is_truth"] is not True
            for row in observable
        ),
        "identity_leaks": sum(row["identity_leaked_without_presence"] for row in rows),
        "resource_bound_exceeded": sum(row["resource_bound_exceeded"] for row in rows),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in rows),
        "unit_rows": unit_rows,
    }


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f5c contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    loci = q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        rows.append(_run_cell(source, local, motif_bases))
    summary = _summarize(rows)
    gates = contract["gates"]
    checks = {
        "presence_observable_positives": summary["presence_observable_positives"] >= gates["minimum_presence_observable_positives"],
        "observable_positive_h1_coverage": summary["observable_positive_h1_coverage"] >= gates["minimum_observable_positive_h1_coverage"],
        "observable_positive_truth_reported": summary["observable_positive_truth_reported"] >= gates["minimum_observable_positive_truth_reported"],
        "systematic_cycle_suppression_exercised": summary["systematic_cells_exercising_cycle_suppression"] >= gates["minimum_systematic_cells_exercising_cycle_suppression"],
        "systematic_error_h1": summary["systematic_error_h1"] <= gates["maximum_systematic_error_h1"],
        "no_target_h1": summary["no_target_h1"] <= gates["maximum_no_target_h1"],
        "chimera_h1": summary["chimera_h1"] <= gates["maximum_chimera_h1"],
        "control_unique": summary["control_unique"] <= gates["maximum_control_unique"],
        "observable_incorrect_unique": summary["observable_incorrect_unique"] <= gates["maximum_observable_incorrect_unique"],
        "identity_leaks": summary["identity_leaks"] <= gates["maximum_identity_leaks"],
        "resource_bound_exceeded": summary["resource_bound_exceeded"] <= gates["maximum_resource_bound_exceeded"],
        "zero_reference_candidates": summary["reference_candidate_count"] == 0,
        "rss": _peak_rss_gib() <= gates["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(
            row["accession"] in set(contract["sealed_reserved_heldout_accessions"])
            for row in rows
        ),
    }
    first = contract["cells"][0]
    local, motif_bases = loci[first["locus_id"]]
    checks["deterministic"] = _run_cell(first, local, motif_bases) == rows[0]
    payload = {
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "summary": summary,
        "checks": checks,
        "passed": all(checks.values()),
        "v21g_authorized": False,
        "reserved_heldout_opened": False,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
    }
    CONFIRMATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("develop", "prepare", "confirm"))
    mode = parser.parse_args().mode
    result = {
        "develop": run_development,
        "prepare": prepare_contract,
        "confirm": run_confirmation,
    }[mode]()
    print(json.dumps({
        "mode": mode,
        "passed": result.get("passed"),
        "summary": result.get("summary"),
        "checks": result.get("checks"),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
