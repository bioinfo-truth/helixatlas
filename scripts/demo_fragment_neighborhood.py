"""Print two bounded mechanism examples: python -m scripts.demo_fragment_neighborhood."""
from __future__ import annotations

import json

from helixatlas_path.fragment_neighborhood import (
    NeighborhoodConfig,
    NeighborQuery,
    RegionId,
    build_fragment_neighborhood,
    refine_fragment_neighborhood,
    evaluate_neighbors,
    evaluate_neighbor_combinations,
)
from helixatlas_path.solver import PairObservation


def _rows(evaluation, molecule_id):
    return [
        {
            "neighbors": list(combo.neighbors),
            "compatibility_log_weight": round(response.log_weight, 6),
            "applicability": response.applicability,
        }
        for combo in evaluation.combinations
        for response in combo.responses
        if response.molecule_id == molecule_id
    ]


def demonstrate() -> dict:
    config = NeighborhoodConfig(k=3, radius=16)
    seed = PairObservation("seed", "AACGTACG", "CCC")
    before = build_fragment_neighborhood(seed, config=config)
    after = refine_fragment_neighborhood(before, [PairObservation("partial", "CGTT", "TTTTT")])
    region = RegionId("R1", 2, "CGT")
    initial = evaluate_neighbors(before, region)
    updated = evaluate_neighbors(after, region)

    seed2 = PairObservation("seed", "ACG", "CCC")
    repeated = PairObservation("repeat", "AACGATTTTCACGC", "TTTTT")
    problem = build_fragment_neighborhood(seed2, [repeated], config)
    source = RegionId("R1", 0, "ACG")
    incoming = evaluate_neighbors(problem, source, "incoming")
    outgoing = evaluate_neighbors(problem, source, "outgoing")
    joint = evaluate_neighbor_combinations(problem, (
        NeighborQuery(source, "incoming"), NeighborQuery(source, "outgoing"),
    ))
    interesting = {("AAC", "CGA"), ("CAC", "CGC"), ("AAC", "CGC"), ("CAC", "CGA")}
    return {
        "qualification_claimed": False,
        "scope": "conditional_seed_relative_mechanism",
        "internal_partial_overlap": {
            "seed_R1": seed.r1,
            "new_read": "CGTT",
            "source_region": {"frame": "R1", "offset": 2, "node": "CGT"},
            "legal_successors": ["GTA", "GTC", "GTG", "GTT"],
            "classes_before": len(initial.classes),
            "classes_after": len(updated.classes),
            "new_molecule_responses": _rows(updated, "partial"),
            "status": updated.status,
            "seed_origin_status": after.seed_origin_status,
            "bridge_sequence": after.skeleton.bridge.sequence,
        },
        "one_molecule_repeat_joint_relation": {
            "raw_read": repeated.r1,
            "incoming_marginals": _rows(incoming, "repeat"),
            "outgoing_marginals": _rows(outgoing, "repeat"),
            "selected_joint_responses": [row for row in _rows(joint, "repeat")
                                         if tuple(row["neighbors"]) in interesting],
            "all_joint_combinations_retained": len(joint.combinations),
            "genome_copy_status": problem.genome_copy_status,
            "bridge_sequence": problem.skeleton.bridge.sequence,
        },
        "note": "Weights are compatibility opinions, not calibrated posteriors or physical-copy assignments.",
    }


if __name__ == "__main__":
    print(json.dumps(demonstrate(), ensure_ascii=False, indent=2, allow_nan=False))
