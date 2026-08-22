"""Freeze and run the V21p observed-cover full development integration."""

from __future__ import annotations

import argparse
import hashlib
import json
from dataclasses import asdict
from pathlib import Path

import kmer_sphere_v21j5_suffix_oracle as v21j5
import kmer_sphere_v21m_real_e0_bubble_extraction as v21m
import kmer_sphere_v21n_joint_bubble_full_development as v21n
from helixatlas_path import (
    BubbleExtractionConfig,
    SphereEvidenceConfig,
    build_pair_independent_e0,
    build_resolution_equivalence,
    extract_sphere_bubble_evidence,
    infer_joint_bubble_explanations,
    joint_inputs_from_extraction,
    merge_bubble_presence_opinions,
)
from kmer_sphere_v21b_observable_benchmark import sha256


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/116"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21p-cover-merge-development-preregistration.md"
)
CONTRACT = Path("results/kmer_sphere_v21p_cover_merge_development_contract.json")
RESULT = Path("results/kmer_sphere_v21p_cover_merge_development.json")
V21O_RESULT = Path("results/kmer_sphere_v21o_observed_path_cover.json")


def prepare_contract() -> dict:
    prior = json.loads(v21n.CONTRACT.read_text())
    v21o = json.loads(V21O_RESULT.read_text())
    if not v21o["passed"] or json.loads(v21n.RESULT.read_text())["passed"]:
        raise RuntimeError("V21n/V21o boundary drift")
    extraction = BubbleExtractionConfig()
    payload = {
        **{
            key: prior[key]
            for key in (
                "experimental_unit",
                "nesting",
                "blocking",
                "within_cell_control",
                "development_accessions",
                "reserved_heldout_accessions",
                "technical_seed",
                "geometries",
                "contexts",
                "sample_types",
                "path_carrier",
                "baseline",
            )
        },
        "schema_version": 1,
        "experiment": "v21p_cover_merge_full_development",
        "issue": ISSUE,
        "status": "frozen_before_full_development_replay",
        "inference_class": "revealed_full_development_replay_not_qualification",
        "merge_semantics": {
            "neutral": "preserve_existing_input_factor_without_creating_presence",
            "biological": "retain_input_factor",
            "error_or_applicable_unresolved": "suppress_presence_support",
            "incomplete_cover": "explicit_extraction_abstention",
        },
        "extraction_config": asdict(extraction),
        "gates": {
            **prior["gates"],
            "minimum_neutral_multiexplanation_factors": 1,
            "maximum_neutral_abstention_overlap": 0,
            "maximum_stored_pathlet_states": 256,
            "maximum_plugin_created_presence": 0,
        },
        "source_artifact_sha256": {
            "helixatlas_path/bubble_presence.py": sha256(
                Path("helixatlas_path/bubble_presence.py")
            ),
            "helixatlas_path/sphere_bubble_extraction.py": sha256(
                Path("helixatlas_path/sphere_bubble_extraction.py")
            ),
            "helixatlas_path/sphere_joint_denoise.py": sha256(
                Path("helixatlas_path/sphere_joint_denoise.py")
            ),
            "helixatlas_path/resolution_equivalence.py": sha256(
                Path("helixatlas_path/resolution_equivalence.py")
            ),
            "kmer_sphere_v21n_joint_bubble_full_development.py": sha256(
                Path("kmer_sphere_v21n_joint_bubble_full_development.py")
            ),
            "kmer_sphere_v21p_cover_merge_development.py": sha256(
                Path("kmer_sphere_v21p_cover_merge_development.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(v21j5.CONTRACT): sha256(v21j5.CONTRACT),
            str(v21j5.RESULT): sha256(v21j5.RESULT),
            str(v21n.CONTRACT): sha256(v21n.CONTRACT),
            str(v21n.RESULT): sha256(v21n.RESULT),
            str(v21m.CONTRACT): sha256(v21m.CONTRACT),
            str(v21m.RESULT): sha256(v21m.RESULT),
            str(V21O_RESULT): sha256(V21O_RESULT),
        },
        "stopping_rule": (
            "run once and publish every failed gate without threshold, fixture, "
            "or algorithm repair; any anomaly stops for discussion"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _v21m_error_controls() -> list[dict]:
    contract, selected = v21m._target_cells()
    sphere_config = SphereEvidenceConfig(**contract["path_carrier"])
    extraction_config = BubbleExtractionConfig()
    rows = []
    for label in ("klebsiella_false", "salmonella_false"):
        cell, major, _truth_path = selected[label]
        evidence = build_pair_independent_e0(cell["pairs"], major, sphere_config)
        equivalence, _audit = build_resolution_equivalence(
            evidence, major, sphere_config
        )
        extraction = extract_sphere_bubble_evidence(
            evidence,
            cell["pairs"],
            major,
            sphere_config,
            extraction_config,
            equivalence,
        )
        events, relations = joint_inputs_from_extraction(extraction)
        joint = infer_joint_bubble_explanations(events, relations)
        merge = merge_bubble_presence_opinions(
            tuple(row.factor_id for row in evidence.factors), extraction, joint
        )
        rows.append(
            {
                "case": label,
                "event_opinions": [row.opinion for row in joint.event_opinions],
                "h1_emitted": merge.h1_emitted,
                "abstained_factor_ids": list(merge.abstained_factor_ids),
            }
        )
    return rows


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"source drift: {name}")

    resolution_cache = {}
    cover_states = set()
    neutral_factors = set()
    neutral_abstention_overlap = set()
    maximum_pathlets = 0
    plugin_created_presence = 0

    def tracked_extraction(
        evidence, pairs, major_context, sphere_config, extraction_config
    ):
        nonlocal maximum_pathlets
        key = (
            evidence.language.state_sha256,
            hashlib.sha256(major_context.encode("ascii")).hexdigest(),
        )
        equivalence = resolution_cache.get(key)
        if equivalence is None:
            equivalence, _audit = build_resolution_equivalence(
                evidence, major_context, sphere_config
            )
            resolution_cache[key] = equivalence
        result = extract_sphere_bubble_evidence(
            evidence,
            pairs,
            major_context,
            sphere_config,
            extraction_config,
            equivalence,
        )
        abstained = {row.factor_id for row in result.abstained_factors}
        neutral_abstention_overlap.update(abstained & set(result.neutral_factor_ids))
        for row in result.cover_classes:
            cover_states.add((key, row.factor_id, row.status))
        neutral_factors.update((key, factor_id) for factor_id in result.neutral_factor_ids)
        maximum_pathlets = max(
            maximum_pathlets,
            result.audit["stored_pathlet_states"],
        )
        return result

    def tracked_local_semantic(extraction):
        return v21n._digest(
            {
                "cover_classes": extraction.cover_classes,
                "neutral_factor_ids": extraction.neutral_factor_ids,
                "events": extraction.events,
                "local_relations": extraction.local_relations,
                "abstained": extraction.abstained_factors,
            }
        )

    def tracked_merge(*args, **kwargs):
        nonlocal plugin_created_presence
        result = merge_bubble_presence_opinions(*args, **kwargs)
        plugin_created_presence += int(result.audit["presence_created_by_plugin"])
        return result

    old = {
        "contract": v21n.CONTRACT,
        "issue": v21n.ISSUE,
        "extract": v21n.extract_sphere_bubble_evidence,
        "local": v21n._local_semantic,
        "merge": v21n.merge_bubble_presence_opinions,
    }
    v21n.CONTRACT = CONTRACT
    v21n.ISSUE = ISSUE
    v21n.extract_sphere_bubble_evidence = tracked_extraction
    v21n._local_semantic = tracked_local_semantic
    v21n.merge_bubble_presence_opinions = tracked_merge
    try:
        payload = v21n.run()
    finally:
        v21n.CONTRACT = old["contract"]
        v21n.ISSUE = old["issue"]
        v21n.extract_sphere_bubble_evidence = old["extract"]
        v21n._local_semantic = old["local"]
        v21n.merge_bubble_presence_opinions = old["merge"]

    error_controls = _v21m_error_controls()
    extra_checks = {
        "neutral_multiexplanation_exercised": len(neutral_factors)
        >= contract["gates"]["minimum_neutral_multiexplanation_factors"],
        "zero_neutral_abstention_overlap": len(neutral_abstention_overlap)
        <= contract["gates"]["maximum_neutral_abstention_overlap"],
        "pathlet_state_bound": maximum_pathlets
        <= contract["gates"]["maximum_stored_pathlet_states"],
        "zero_plugin_created_presence": plugin_created_presence
        <= contract["gates"]["maximum_plugin_created_presence"],
        "v21m_error_controls_unresolved_without_presence": all(
            set(row["event_opinions"]) == {"unresolved"}
            and not row["h1_emitted"]
            and not row["abstained_factor_ids"]
            for row in error_controls
        ),
    }
    payload["checks"].update(extra_checks)
    payload["summary"].update(
        {
            "neutral_multiexplanation_factor_count": len(neutral_factors),
            "neutral_cover_status_counts": {
                status: sum(row[2] == status for row in cover_states)
                for status in sorted({row[2] for row in cover_states})
            },
            "neutral_abstention_overlap_count": len(neutral_abstention_overlap),
            "maximum_stored_pathlet_states": maximum_pathlets,
            "plugin_created_presence_count": plugin_created_presence,
        }
    )
    payload["v21m_error_controls"] = error_controls
    payload["passed"] = all(payload["checks"].values())
    payload["decision"] = (
        "authorize_new_genome_disjoint_qualification_design"
        if payload["passed"]
        else "stop_automatic_issue_chain_and_discuss_anomaly"
    )
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    payload = prepare_contract() if args.prepare_contract else run()
    if not args.prepare_contract:
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
