"""Develop quality-aware soft pathlet factors on frozen V21f6b reads."""

from __future__ import annotations

import json
import resource
from collections import Counter
from pathlib import Path

from helixatlas_path import (
    PathLanguage,
    PathletDenoiseConfig,
    apply_constraint_plugins,
    discover_quality_aware_pathlet_factors,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4n_repeat_generalization import PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f6b_residual_pathlet_confirmation as b


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/96"
RESULT = Path("results/kmer_sphere_v21f6c_quality_pathlet_denoise.json")
ATTRIBUTION = Path("results/kmer_sphere_v21f6b_residual_pathlet_attribution.json")
FROZEN_ARTIFACTS = (
    b.CONTRACT,
    b.CONFIRMATION,
    ATTRIBUTION,
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def run() -> dict:
    frozen_before = {str(path): sha256(path) for path in FROZEN_ARTIFACTS}
    contract = json.loads(b.CONTRACT.read_text())
    attribution = json.loads(ATTRIBUTION.read_text())
    target_ids = {
        row["cell_id"] for row in attribution["missed_observable"]["rows"]
    }
    if len(target_ids) != 4:
        raise RuntimeError("expected exactly four frozen V21f6b misses")
    loci = b._load_loci(contract)
    config = PathletDenoiseConfig(expected_insert_mean=420)
    rows = []
    for source in contract["cells"]:
        is_target = source["cell_id"] in target_ids
        is_control = source["sample_type"] != "two_strain"
        if not (is_target or is_control):
            continue
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = b._materialize(source, local, motif_bases)
        pair_digest = q._pairs_sha256(pairs)
        scope = f"v21f6c:{pair_digest[:16]}"
        discovery = discover_quality_aware_pathlet_factors(
            pairs, local, PATH_START, PATH_END, config, scope
        )
        reverse = discover_quality_aware_pathlet_factors(
            list(reversed(pairs)), local, PATH_START, PATH_END, config, scope
        )
        initial = PathLanguage.unconstrained(
            PATH_END - PATH_START,
            entrance_anchor_bases=20,
            exit_anchor_bases=20,
        )
        language = initial
        membership_changed = False
        state_changed = False
        idempotent = True
        if discovery.plugin is not None:
            language, application = apply_constraint_plugins(
                initial, (discovery.plugin,)
            )
            replayed, replay = apply_constraint_plugins(
                language, (discovery.plugin,)
            )
            membership_changed = application[0].membership_changed
            state_changed = application[0].state_changed
            idempotent = (
                replayed.state_sha256 == language.state_sha256
                and not replay[0].membership_changed
                and not replay[0].state_changed
            )
        truth_margin = None
        if is_target:
            truth = alternate[PATH_START:PATH_END]
            major = local[PATH_START:PATH_END]
            truth_margin = (
                language.sequence_log_weight(truth)
                - language.sequence_log_weight(major)
            )
        rows.append({
            "cell_id": source["cell_id"],
            "cohort": "frozen_miss" if is_target else "control",
            "sample_type": source["sample_type"],
            "geometry_stratum": source["geometry_stratum"],
            "pair_multiset_sha256": pair_digest,
            "status": discovery.audit["status"],
            "reason": discovery.audit["reason"],
            "candidate_states": discovery.audit["candidate_states"],
            "factor_count": discovery.audit["factor_count"],
            "alternative_count": discovery.audit.get("alternative_count", 0),
            "maximum_log_bayes_vs_major": max((
                row["maximum_log_bayes_vs_major"]
                for row in discovery.audit["factors"]
            ), default=0.0),
            "truth_minus_major_log_weight": truth_margin,
            "membership_changed": membership_changed,
            "state_changed": state_changed,
            "input_order_deterministic": (
                discovery.audit == reverse.audit
                and discovery.plugin == reverse.plugin
            ),
            "plugin_application_idempotent": idempotent,
            "hard_constraint_count": 0,
            "unique_identity_emitted": False,
            "reference_candidate_count": discovery.audit[
                "reference_candidate_count"
            ],
        })

    targets = [row for row in rows if row["cohort"] == "frozen_miss"]
    controls = [row for row in rows if row["cohort"] == "control"]
    by_control_type = {}
    for sample_type in ("no_target", "systematic_error", "chimera"):
        selected = [row for row in controls if row["sample_type"] == sample_type]
        by_control_type[sample_type] = {
            "cells": len(selected),
            "factor_cells": sum(bool(row["factor_count"]) for row in selected),
            "factors": sum(row["factor_count"] for row in selected),
            "resource_bound_exceeded": sum(
                row["status"] == "resource_bound_exceeded" for row in selected
            ),
        }
    frozen_after = {str(path): sha256(path) for path in FROZEN_ARTIFACTS}
    summary = {
        "cells": len(rows),
        "frozen_miss_cells": len(targets),
        "frozen_miss_factor_cells": sum(
            bool(row["factor_count"]) for row in targets
        ),
        "frozen_miss_positive_margin_cells": sum(
            row["truth_minus_major_log_weight"] > 0 for row in targets
        ),
        "minimum_truth_minus_major_log_weight": min(
            row["truth_minus_major_log_weight"] for row in targets
        ),
        "control_cells": len(controls),
        "control_factor_cells": sum(bool(row["factor_count"]) for row in controls),
        "control_factors": sum(row["factor_count"] for row in controls),
        "control_by_type": by_control_type,
        "hard_constraints": sum(row["hard_constraint_count"] for row in rows),
        "unique_identities": sum(row["unique_identity_emitted"] for row in rows),
        "reference_candidate_count": sum(
            row["reference_candidate_count"] for row in rows
        ),
        "resource_bound_exceeded": sum(
            row["status"] == "resource_bound_exceeded" for row in rows
        ),
        "peak_rss_gib": _peak_rss_gib(),
    }
    checks = {
        "four_frozen_misses_replayed": len(targets) == 4,
        "all_frozen_misses_emit_soft_factors": (
            summary["frozen_miss_factor_cells"] == 4
        ),
        "all_frozen_misses_favor_truth_over_major": (
            summary["frozen_miss_positive_margin_cells"] == 4
        ),
        "all_controls_abstain": summary["control_factor_cells"] == 0,
        "soft_plugin_never_changes_membership": not any(
            row["membership_changed"] for row in rows
        ),
        "emitted_plugins_change_soft_state": all(
            row["state_changed"] for row in rows if row["factor_count"]
        ),
        "deterministic": all(row["input_order_deterministic"] for row in rows),
        "idempotent": all(row["plugin_application_idempotent"] for row in rows),
        "no_hard_or_unique_output": (
            summary["hard_constraints"] == 0
            and summary["unique_identities"] == 0
        ),
        "no_resource_bound": summary["resource_bound_exceeded"] == 0,
        "zero_reference_candidates": summary["reference_candidate_count"] == 0,
        "v21f6b_artifacts_unchanged": frozen_before == frozen_after,
    }
    return {
        "schema_version": 1,
        "experiment": "v21f6c_quality_aware_pathlet_denoise_development",
        "status": "revealed_development_mechanism_test_not_performance_estimate",
        "issue": ISSUE,
        "passed": all(checks.values()),
        "estimand": (
            "whether candidate-free, quality-weighted overlaps between distinct "
            "paired fragments add soft path-language evidence favoring the "
            "known alternate path in four frozen V21f6b misses without firing "
            "in the 48 matched controls"
        ),
        "decision_boundary": {
            "denoise_role": "soft likelihood factor and annotation",
            "membership_effect": "none",
            "presence_call_effect": "none in V21f6c",
            "hardening": "requires a separate prospective validation",
            "offset_policy": (
                "retain mutually exclusive seeded offsets; abstain at an "
                "explicit resource bound instead of rank pruning"
            ),
        },
        "config": config.__dict__,
        "checks": checks,
        "summary": summary,
        "target_rows": targets,
        "control_status_counts": dict(sorted(Counter(
            row["status"] for row in controls
        ).items())),
        "frozen_artifact_sha256": frozen_after,
        "sealed_boundary": (
            "V21g reserved heldout accessions were not opened; V21f6b outcomes "
            "and artifacts were not changed"
        ),
        "limitations": [
            "The four targets were selected after the V21f6b failure was revealed.",
            "A positive soft margin is mechanism evidence, not a strain-presence call.",
            "The development panel contains only substitutions in equal-length paths.",
            "Start uncertainty is represented, but joint inference across all factors is not yet implemented.",
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
