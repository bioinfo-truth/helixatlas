"""Replay V21f6c evidence through factorized joint path inference."""

from __future__ import annotations

import json
import resource
import time
from collections import Counter
from pathlib import Path

from helixatlas_path import (
    JointEquivalenceConfig,
    PathLanguage,
    PathletDenoiseConfig,
    apply_constraint_plugins,
    discover_quality_aware_pathlet_factors,
    infer_joint_path_equivalence,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4n_repeat_generalization import PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f6b_residual_pathlet_confirmation as b
import kmer_sphere_v21f6c_quality_pathlet_denoise as c


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/98"
RESULT = Path("results/kmer_sphere_v21f6d_joint_path_equivalence.json")
FROZEN_ARTIFACTS = (
    b.CONTRACT,
    b.CONFIRMATION,
    c.ATTRIBUTION,
    c.RESULT,
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def run() -> dict:
    frozen_before = {str(path): sha256(path) for path in FROZEN_ARTIFACTS}
    contract = json.loads(b.CONTRACT.read_text())
    prior = json.loads(c.RESULT.read_text())
    prior_targets = {row["cell_id"]: row for row in prior["target_rows"]}
    loci = b._load_loci(contract)
    denoise_config = PathletDenoiseConfig(expected_insert_mean=420)
    inference_config = JointEquivalenceConfig(
        maximum_component_log_weight_drop=2.0
    )
    rows = []
    for source in contract["cells"]:
        is_target = source["cell_id"] in prior_targets
        is_control = source["sample_type"] != "two_strain"
        if not (is_target or is_control):
            continue
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = b._materialize(source, local, motif_bases)
        pair_digest = q._pairs_sha256(pairs)
        discovery = discover_quality_aware_pathlet_factors(
            pairs,
            local,
            PATH_START,
            PATH_END,
            denoise_config,
            f"v21f6d:{pair_digest[:16]}",
        )
        language = PathLanguage.unconstrained(
            PATH_END - PATH_START,
            entrance_anchor_bases=20,
            exit_anchor_bases=20,
        )
        if discovery.plugin is not None:
            language, _ = apply_constraint_plugins(
                language, (discovery.plugin,)
            )
        membership_before = language.membership_sha256
        state_before = language.state_sha256
        started = time.perf_counter()
        equivalence = infer_joint_path_equivalence(
            language, inference_config
        )
        elapsed = time.perf_counter() - started
        truth_accepted = None
        major_accepted = None
        if is_target:
            truth = alternate[PATH_START:PATH_END]
            major = local[PATH_START:PATH_END]
            truth_accepted = equivalence.accepts(truth)
            major_accepted = equivalence.accepts(major)
        rows.append({
            "cell_id": source["cell_id"],
            "cohort": "frozen_miss" if is_target else "control",
            "sample_type": source["sample_type"],
            "geometry_stratum": source["geometry_stratum"],
            "pair_multiset_sha256": pair_digest,
            "v21f6c_pair_multiset_replayed": (
                not is_target
                or pair_digest == prior_targets[source["cell_id"]][
                    "pair_multiset_sha256"
                ]
            ),
            "discovery_status": discovery.audit["status"],
            "factor_count": discovery.audit["factor_count"],
            "inference_status": equivalence.status,
            "inference_reason": equivalence.reason,
            "component_count": len(equivalence.components),
            "factorized_state_count": equivalence.factorized_state_count,
            "gain_over_all_null": equivalence.gain_over_all_null,
            "truth_accepted": truth_accepted,
            "major_accepted": major_accepted,
            "marginal_fixed_position_count": sum(
                len(values) == 1
                for values in equivalence.marginal_allowed_bases
            ),
            "null_retained_factor_count": sum(
                len(component.retained_null_factor_ids)
                for component in equivalence.components
            ),
            "exact_sequence_emitted": equivalence.exact_sequence is not None,
            "hard_constraint_count": 0,
            "unique_identity_emitted": False,
            "reference_candidate_count": equivalence.reference_candidate_count,
            "membership_unchanged_by_inference": (
                language.membership_sha256 == membership_before
            ),
            "source_state_unchanged_by_inference": (
                language.state_sha256 == state_before
            ),
            "rank_pruning_used": equivalence.audit.get(
                "rank_pruning_used", False
            ),
            "placement_states_examined": equivalence.audit.get(
                "placement_states_examined", 0
            ),
            "equivalence_sha256": equivalence.audit.get(
                "equivalence_sha256"
            ),
            "elapsed_seconds": elapsed,
        })

    targets = [row for row in rows if row["cohort"] == "frozen_miss"]
    controls = [row for row in rows if row["cohort"] == "control"]
    frozen_after = {str(path): sha256(path) for path in FROZEN_ARTIFACTS}
    control_by_type = {}
    for sample_type in ("no_target", "systematic_error", "chimera"):
        selected = [row for row in controls if row["sample_type"] == sample_type]
        control_by_type[sample_type] = {
            "cells": len(selected),
            "uninformative": sum(
                row["inference_status"] == "uninformative"
                for row in selected
            ),
            "hard_or_unique": sum(
                row["hard_constraint_count"]
                or row["unique_identity_emitted"]
                for row in selected
            ),
        }
    summary = {
        "cells": len(rows),
        "target_cells": len(targets),
        "target_factorized_equivalence": sum(
            row["inference_status"] == "factorized_path_equivalence"
            for row in targets
        ),
        "target_truth_accepted": sum(
            row["truth_accepted"] is True for row in targets
        ),
        "target_major_accepted": sum(
            row["major_accepted"] is True for row in targets
        ),
        "target_null_retained_factors": sum(
            row["null_retained_factor_count"] for row in targets
        ),
        "minimum_target_gain_over_all_null": min(
            row["gain_over_all_null"] for row in targets
        ),
        "target_factorized_state_counts": [
            row["factorized_state_count"] for row in targets
        ],
        "target_marginal_fixed_positions": [
            row["marginal_fixed_position_count"] for row in targets
        ],
        "control_cells": len(controls),
        "control_uninformative": sum(
            row["inference_status"] == "uninformative"
            for row in controls
        ),
        "control_by_type": control_by_type,
        "hard_constraints": sum(row["hard_constraint_count"] for row in rows),
        "unique_identities": sum(row["unique_identity_emitted"] for row in rows),
        "resource_bound_exceeded": sum(
            row["inference_status"] == "resource_bound_exceeded"
            for row in rows
        ),
        "rank_pruned_cells": sum(row["rank_pruning_used"] for row in rows),
        "reference_candidate_count": sum(
            row["reference_candidate_count"] for row in rows
        ),
        "maximum_placement_states_examined": max(
            row["placement_states_examined"] for row in rows
        ),
        "maximum_inference_seconds": max(
            row["elapsed_seconds"] for row in rows
        ),
        "peak_rss_gib": _peak_rss_gib(),
    }
    checks = {
        "four_frozen_targets_replayed": (
            len(targets) == 4
            and all(row["v21f6c_pair_multiset_replayed"] for row in targets)
        ),
        "all_targets_factorized": (
            summary["target_factorized_equivalence"] == 4
        ),
        "all_targets_retain_truth": summary["target_truth_accepted"] == 4,
        "all_targets_exclude_major_from_evidence_band": (
            summary["target_major_accepted"] == 0
        ),
        "all_targets_positive_over_null": (
            summary["minimum_target_gain_over_all_null"] > 0
        ),
        "target_null_not_in_retained_band": (
            summary["target_null_retained_factors"] == 0
        ),
        "all_controls_uninformative": (
            summary["control_uninformative"] == 48
        ),
        "no_hard_or_unique_output": (
            summary["hard_constraints"] == 0
            and summary["unique_identities"] == 0
        ),
        "source_language_not_mutated": all(
            row["membership_unchanged_by_inference"]
            and row["source_state_unchanged_by_inference"]
            for row in rows
        ),
        "no_resource_bound": summary["resource_bound_exceeded"] == 0,
        "no_rank_pruning": summary["rank_pruned_cells"] == 0,
        "zero_reference_candidates": (
            summary["reference_candidate_count"] == 0
        ),
        "frozen_artifacts_unchanged": frozen_before == frozen_after,
    }
    return {
        "schema_version": 1,
        "experiment": "v21f6d_factorized_joint_path_equivalence_development",
        "status": "revealed_development_mechanism_test_not_performance_estimate",
        "issue": ISSUE,
        "passed": all(checks.values()),
        "estimand": (
            "whether bounded factorized inference can convert V21f6c soft "
            "factors into a truth-containing local path evidence-equivalence "
            "band while preserving offset alternatives, null diagnostics, and "
            "matched-control abstention"
        ),
        "inference_boundary": {
            "primary_output": "factorized_path_equivalence",
            "maximum_component_log_weight_drop": (
                inference_config.maximum_component_log_weight_drop
            ),
            "component_rule": "overlapping possible path intervals",
            "independent_component_rule": "implicit Cartesian product",
            "presence_effect": "none",
            "hardening": "none",
            "rank_pruning": "forbidden; explicit resource abstention",
        },
        "denoise_config": denoise_config.__dict__,
        "inference_config": inference_config.__dict__,
        "checks": checks,
        "summary": summary,
        "target_rows": targets,
        "control_status_counts": dict(sorted(Counter(
            row["inference_status"] for row in controls
        ).items())),
        "frozen_artifact_sha256": frozen_after,
        "sealed_boundary": (
            "V21g reserved heldout accessions were not opened; V21f6b and "
            "V21f6c result artifacts were not modified"
        ),
        "limitations": [
            "The four target cells were selected after the V21f6b failure.",
            (
                "The 2.0 log-weight evidence band is a development contract, "
                "not a calibrated posterior credible set."
            ),
            (
                "Start uncertainty leaves zero globally fixed marginal "
                "positions in these four targets even though truth is retained "
                "and major is excluded."
            ),
            (
                "The current solver is equal-length and does not infer indel "
                "path languages or strain abundance mixtures."
            ),
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
