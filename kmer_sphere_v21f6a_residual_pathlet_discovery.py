"""V21f6a mechanism test for candidate-free residual pathlet discovery."""

from __future__ import annotations

import json
from pathlib import Path

from helixatlas_path import (
    PathLanguage,
    ResidualPathletDiscoveryConfig,
    apply_constraint_plugins,
    discover_replicated_residual_pathlets,
    integrate_presence_and_identity,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4n_repeat_generalization import PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f5b_fragment_error_class as b


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/92"
RESULT = Path("results/kmer_sphere_v21f6a_residual_pathlet_discovery.json")
TARGETS = {
    (
        "GCF_026015485.1_v21f5b_1",
        2026090101,
    ),
    (
        "GCF_026015485.1_v21f5b_2",
        2026090102,
    ),
}


def _cohort(row: dict) -> str:
    if row["sample_type"] != "two_strain":
        return "control"
    if (
        row["condition"] == "wide_linkage"
        and (row["locus_id"], row["technical_seed"]) in TARGETS
    ):
        return "primary_h0_miss"
    return "secondary_positive_audit"


def _identity_from_languages(languages: list[PathLanguage]) -> dict:
    classes = []
    for language in languages:
        classes.extend(language.to_conditional_identity().get("classes", []))
    return {
        "status": "conditional_identity" if classes else "h1_geometry_unresolved",
        "reason": (
            "replicated_residual_pathlet_languages"
            if classes else "no_replicated_residual_pathlet_language"
        ),
        "classes": classes,
        "reference_candidate_count": 0,
    }


def run() -> dict:
    contract = json.loads(b.CONTRACT.read_text())
    prior = {
        row["cell_id"]: row
        for row in json.loads(b.CONFIRMATION.read_text())["rows"]
    }
    loci = q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = b._materialize(source, local, motif_bases)
        config = ResidualPathletDiscoveryConfig(
            expected_insert_mean=source["insert_mean"]
        )
        pair_digest = q._pairs_sha256(pairs)
        # Constraint identity is derived only from the opaque read multiset;
        # sample type, truth labels, and source prefixes never enter discovery.
        scope = f"v21f6a:{pair_digest[:16]}"
        discovery = discover_replicated_residual_pathlets(
            pairs, local, PATH_START, PATH_END, config, scope
        )
        repeated = discover_replicated_residual_pathlets(
            list(reversed(pairs)), local, PATH_START, PATH_END, config, scope
        )
        languages = []
        idempotent = True
        for plugin in discovery.plugins:
            initial = PathLanguage.unconstrained(
                PATH_END - PATH_START,
                entrance_anchor_bases=20,
                exit_anchor_bases=20,
            )
            language, _ = apply_constraint_plugins(initial, (plugin,))
            replayed, results = apply_constraint_plugins(language, (plugin,))
            idempotent &= (
                language.membership_sha256 == replayed.membership_sha256
                and not results[0].membership_changed
            )
            languages.append(language)
        conditional_identity = _identity_from_languages(languages)
        call = integrate_presence_and_identity(
            {
                "status": "h1_added" if languages else "h0_sufficient",
                "reference_candidate_count": 0,
            },
            {
                "status": "linkage_insufficient_abstention",
                "reference_candidate_count": 0,
            },
            conditional_identity if languages else None,
        )
        truth = (
            alternate[PATH_START:PATH_END]
            if alternate is not None else None
        )
        compatible = [
            language.accepts(truth) for language in languages
        ] if truth else []
        exact_substrings = [
            all(
                truth[pathlet.start : pathlet.start + len(pathlet.sequence)]
                == pathlet.sequence
                for pathlet in plugin.pathlets
            )
            for plugin in discovery.plugins
        ] if truth else []
        old = prior[source["cell_id"]]
        rows.append({
            **source,
            "cohort": _cohort(source),
            "pair_multiset_sha256": pair_digest,
            "pair_multiset_replayed": (
                q._pairs_sha256(pairs) == old["pair_multiset_sha256"]
            ),
            "prior_presence_observable": old.get("presence_observable"),
            "prior_path_observable": old.get("path_observable"),
            "prior_presence_status": old["presence_status"],
            "prior_h1_emitted": old["h1_emitted"],
            "discovery": discovery.audit,
            "reversed_input_deterministic": (
                discovery.audit == repeated.audit
                and discovery.plugins == repeated.plugins
            ),
            "plugin_application_idempotent": idempotent,
            "language_count": len(languages),
            "language_membership_sha256": [
                language.membership_sha256 for language in languages
            ],
            "truth_compatible_languages": sum(compatible),
            "all_languages_truth_compatible": all(compatible) if compatible else None,
            "all_pathlets_exact_truth_substrings": (
                all(exact_substrings) if exact_substrings else None
            ),
            "fixed_internal_positions": [
                language.to_conditional_identity()["classes"][0][
                    "fixed_internal_position_count"
                ]
                for language in languages
            ],
            "call_status": call["call_status"],
            "h1_emitted": call["h1_emitted"],
            "unique_identity_emitted": call["unique_identity_emitted"],
            "identity_object_type": call["identity_object"]["type"],
            "reference_candidate_count": call["reference_candidate_count"],
        })

    primary = [row for row in rows if row["cohort"] == "primary_h0_miss"]
    controls = [row for row in rows if row["cohort"] == "control"]
    secondary_wide = [
        row for row in rows
        if row["cohort"] == "secondary_positive_audit"
        and row["condition"] == "wide_linkage"
    ]
    discovered_secondary = [row for row in secondary_wide if row["language_count"]]
    summary = {
        "cells": len(rows),
        "primary_h0_misses": len(primary),
        "primary_recovered_conditional": sum(
            row["call_status"] == "h1_conditional_path" for row in primary
        ),
        "primary_truth_compatible": sum(
            row["all_languages_truth_compatible"] is True for row in primary
        ),
        "primary_fixed_internal_positions": [
            row["fixed_internal_positions"] for row in primary
        ],
        "control_cells": len(controls),
        "control_plugins": sum(row["language_count"] for row in controls),
        "control_unique": sum(row["unique_identity_emitted"] for row in controls),
        "secondary_wide_cells": len(secondary_wide),
        "secondary_wide_discovered": len(discovered_secondary),
        "secondary_wide_truth_compatible": sum(
            row["all_languages_truth_compatible"] is True
            for row in discovered_secondary
        ),
        "reference_candidate_count": sum(
            row["reference_candidate_count"] for row in rows
        ),
    }
    checks = {
        "exact_pair_replay": all(row["pair_multiset_replayed"] for row in rows),
        "two_primary_h0_misses": (
            len(primary) == 2
            and all(
                row["prior_presence_observable"]
                and not row["prior_h1_emitted"]
                for row in primary
            )
        ),
        "both_primary_recovered_conditional": (
            summary["primary_recovered_conditional"] == 2
        ),
        "both_primary_truth_compatible": (
            summary["primary_truth_compatible"] == 2
            and all(
                row["all_pathlets_exact_truth_substrings"] is True
                for row in primary
            )
        ),
        "no_control_plugin": summary["control_plugins"] == 0,
        "no_control_unique": summary["control_unique"] == 0,
        "no_unique_from_partial_pathlet": not any(
            row["unique_identity_emitted"] for row in rows
        ),
        "deterministic": all(
            row["reversed_input_deterministic"] for row in rows
        ),
        "idempotent": all(row["plugin_application_idempotent"] for row in rows),
        "all_secondary_discoveries_truth_compatible": (
            bool(discovered_secondary)
            and summary["secondary_wide_truth_compatible"]
            == len(discovered_secondary)
        ),
        "zero_reference_candidates": summary["reference_candidate_count"] == 0,
    }
    payload = {
        "schema_version": 1,
        "experiment": "v21f6a_candidate_free_residual_pathlet_mechanism_test",
        "status": "revealed_development_mechanism_test_not_generalization_estimate",
        "issue": ISSUE,
        "hypothesis": (
            "coordinate-consistent non-major k-mer chains replicated across "
            "independent paired fragments can constrain a conditional path "
            "language before a complete entrance-to-exit path is enumerable"
        ),
        "caller_input_excludes": [
            "truth_sequence",
            "source_label",
            "sample_type",
            "fragment_start",
            "realized_insert",
            "reference_candidate_sequences",
            "permutation_null",
        ],
        "fixed_config": ResidualPathletDiscoveryConfig(
            expected_insert_mean=420
        ).__dict__,
        "summary": summary,
        "checks": checks,
        "passed": all(checks.values()),
        "rows": rows,
        "source_artifacts": {
            str(b.CONTRACT): sha256(b.CONTRACT),
            str(b.CONFIRMATION): sha256(b.CONFIRMATION),
            "helixatlas_path/path_language.py": sha256(
                Path("helixatlas_path/path_language.py")
            ),
            "helixatlas_path/residual_pathlets.py": sha256(
                Path("helixatlas_path/residual_pathlets.py")
            ),
        },
        "sealed_boundary": "V21g reserved heldout accessions were not opened",
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    output = run()
    print(json.dumps({
        "passed": output["passed"],
        "summary": output["summary"],
        "checks": output["checks"],
    }, indent=2, sort_keys=True))
