"""Run the V21i symbolic sphere-path automaton architecture pilot."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from helixatlas_path import (
    OrderedSphereWalkConstraint,
    OrderedSphereWalkPlugin,
    PairedSphereLinkConstraint,
    PairedSphereLinkPlugin,
    SpherePathEquivalence,
    merge_sphere_constraint_opinions,
    publish_sphere_constraint_opinions,
)


def run_pilot() -> dict:
    started = time.perf_counter()
    short = "AACGTT"
    long = "AACCGGTT"
    correct_pairs = ((short, long), (short, long))
    relinked_pairs = ((short, short), (long, long))
    correct_reads = tuple(read for pair in correct_pairs for read in pair)
    relinked_reads = tuple(read for pair in relinked_pairs for read in pair)

    e0 = SpherePathEquivalence.from_ungrouped_reads(
        correct_reads,
        2,
        entrance_kmers=("AA",),
        exit_kmers=("TT",),
    )
    relinked_e0 = SpherePathEquivalence.from_ungrouped_reads(
        relinked_reads,
        2,
        entrance_kmers=("AA",),
        exit_kmers=("TT",),
    )
    checkpoint = OrderedSphereWalkConstraint(
        "read:B", ("AC", "CC", "CG", "GG"), ("read:B:1", "read:B:2")
    )
    narrow_link = PairedSphereLinkConstraint(
        "pair:narrow", ("AA", "AC"), ("GT", "TT"), 1, 1, ("fragment:1",)
    )
    wide_link = PairedSphereLinkConstraint(
        "pair:wide", ("AA", "AC"), ("GT", "TT"), 1, 3, ("fragment:1",)
    )
    checkpoint_language = e0.with_ordered_constraints((checkpoint,))
    narrow = e0.with_paired_constraints((narrow_link,))
    wide = e0.with_paired_constraints((wide_link,))

    e0_paths = {row.sequence for row in e0.iter_paths()}
    checkpoint_paths = {row.sequence for row in checkpoint_language.iter_paths()}
    narrow_paths = {row.sequence for row in narrow.iter_paths()}
    wide_paths = {row.sequence for row in wide.iter_paths()}

    plugins = (
        OrderedSphereWalkPlugin("local", (checkpoint,)),
        PairedSphereLinkPlugin("pair", (wide_link,)),
    )
    opinions = publish_sphere_constraint_opinions(e0, plugins)
    merged, merge_audit = merge_sphere_constraint_opinions(e0, opinions)
    reordered, reordered_audit = merge_sphere_constraint_opinions(
        e0, reversed(opinions)
    )

    orphan = SpherePathEquivalence.empty(2).with_paired_constraints(
        (
            PairedSphereLinkConstraint(
                "pair:orphan", ("AA",), ("TT",), 0, 10, ("fragment:orphan",)
            ),
        )
    )
    dense = SpherePathEquivalence(
        k=1,
        node_labels=("A", "C", "G", "T"),
        transitions=tuple(
            sorted(
                {
                    (0, 1),
                    (0, 2),
                    (1, 1),
                    (1, 2),
                    (1, 3),
                    (2, 1),
                    (2, 2),
                    (2, 3),
                }
            )
        ),
        start_states=(0,),
        accept_states=(3,),
    )
    dense_count_cap = dense.path_count(cap=1_000_000, maximum_edges=24)
    streamed_prefix = [
        row.sequence for row in dense.iter_paths(limit=3, maximum_edges=24)
    ]

    checks = {
        "pair_independent_e0_hash": e0.membership_sha256
        == relinked_e0.membership_sha256,
        "read_multiset_state_hash": e0.state_sha256 == relinked_e0.state_sha256,
        "a_c_has_multiple_explanations": len(e0_paths) == 4,
        "a_b_c_converges_to_one": checkpoint_paths == {long},
        "checkpoint_does_not_expand_graph": (
            checkpoint_language.state_count == e0.state_count
            and checkpoint_language.edge_count == e0.edge_count
        ),
        "narrow_subset_wide_subset_e0": narrow_paths <= wide_paths <= e0_paths,
        "paired_only_cannot_create_h1": orphan.compatibility() is False,
        "opinions_share_e0_revision": len(
            {row.input_membership_sha256 for row in opinions}
        )
        == 1,
        "merge_is_order_invariant": (
            merged.membership_sha256 == reordered.membership_sha256
            and merge_audit == reordered_audit
        ),
        "merge_certifies_subset": merge_audit.output_is_input_subset,
        "merge_does_not_materialize_paths": not merge_audit.paths_materialized,
        "merge_does_not_expand_graph": (
            merge_audit.graph_state_count_before == merge_audit.graph_state_count_after
        ),
        "million_members_remain_four_states": dense_count_cap == 1_000_000
        and dense.state_count == 4,
        "final_output_is_bounded_stream": len(streamed_prefix) == 3,
        "reference_candidate_count_zero": e0.summary()["reference_candidate_count"]
        == 0,
        "rank_pruning_unused": not e0.summary()["rank_pruning_used"],
    }
    return {
        "schema": "helixatlas.kmer_sphere_v21i_symbolic_path_automaton_pilot.v1",
        "status": "pilot_pass" if all(checks.values()) else "pilot_fail",
        "scope": "synthetic_architecture_fixture_only",
        "issue": 107,
        "checks": checks,
        "metrics": {
            "e0_graph_states": e0.state_count,
            "e0_graph_edges": e0.edge_count,
            "e0_member_paths": len(e0_paths),
            "checkpoint_member_paths": len(checkpoint_paths),
            "narrow_member_paths": len(narrow_paths),
            "wide_member_paths": len(wide_paths),
            "dense_graph_states": dense.state_count,
            "dense_member_count_capped": dense_count_cap,
            "streamed_path_prefix_count": len(streamed_prefix),
            "runtime_seconds": time.perf_counter() - started,
        },
        "hashes": {
            "e0_membership_sha256": e0.membership_sha256,
            "relinked_e0_membership_sha256": relinked_e0.membership_sha256,
            "merged_membership_sha256": merged.membership_sha256,
        },
        "paths": {
            "e0": sorted(e0_paths),
            "after_checkpoint": sorted(checkpoint_paths),
            "narrow": sorted(narrow_paths),
            "wide": sorted(wide_paths),
            "streamed_prefix": streamed_prefix,
        },
        "merge_audit": asdict_merge(merge_audit),
        "heldout_genomes_opened": False,
        "reference_candidates_used": 0,
        "rank_pruning_used": False,
        "promotion_authorized": False,
    }


def asdict_merge(value) -> dict:
    return {
        "input_membership_sha256": value.input_membership_sha256,
        "output_membership_sha256": value.output_membership_sha256,
        "plugin_ids": list(value.plugin_ids),
        "opinion_statuses": [list(row) for row in value.opinion_statuses],
        "output_is_input_subset": value.output_is_input_subset,
        "graph_state_count_before": value.graph_state_count_before,
        "graph_state_count_after": value.graph_state_count_after,
        "paths_materialized": value.paths_materialized,
        "compatibility": value.compatibility,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/kmer_sphere_v21i_symbolic_path_automaton_pilot.json"),
    )
    args = parser.parse_args()
    result = run_pilot()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(
        json.dumps(
            {
                "status": result["status"],
                "checks_passed": sum(result["checks"].values()),
                "checks_total": len(result["checks"]),
                "output": str(args.output),
            }
        )
    )
    if result["status"] != "pilot_pass":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
