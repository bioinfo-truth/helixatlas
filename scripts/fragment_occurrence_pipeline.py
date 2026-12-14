"""Run occurrence-local exact inference from paired-read JSON windows."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from helixatlas_path.solver import PairObservation
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_joint_flow import measure_block, solve_joint
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_occurrence_capacity import check_capacity
from scripts.fragment_pipeline import local_record


def infer_panel(payload):
    windows = payload["windows"]
    if not windows:
        raise ValueError("at least one seed window is required")
    marker = payload.get("marker_flow")
    calibrated = marker is not None and all("copy_capacity" in window for window in windows)
    status = "bounded_complete" if calibrated else "genome_copy_unresolved"
    local, blocks = {}, []
    for window in windows:
        seed = PairObservation(**window["seed"])
        if seed.pair_id in local:
            raise ValueError("seed window identifiers must be unique")
        fragments = tuple(PairObservation(**row) for row in window["fragments"])
        queries = window.get("count_queries", ())
        compress = window.get("compress_allocations", "count_queries" in window)
        if type(compress) is not bool:
            raise ValueError("compress_allocations must be a boolean")
        result = infer_occurrences(seed, fragments, GrowthConfig(**window.get("growth", {})),
                                   compress_allocations=compress and not calibrated)
        local[seed.pair_id] = local_record(result.inference) | {
            "owner_groups": result.owners, "ambiguous_molecules": result.ambiguous,
            "overlap_checks": result.overlap_checks, "expanded_layouts": result.expanded_layouts,
        }
        if compress or queries:
            capacity = result.capacity
            local[seed.pair_id]["capacity_mode"] = "calibrated_exact" if calibrated else result.capacity_mode
            if capacity is not None:
                local[seed.pair_id]["allocation_groups"] = {
                    name: {"capacity": len(result.owners[name]), "layouts": tuple(layouts)}
                    for name, layouts in capacity.terms.items()
                }
            if queries:
                local[seed.pair_id]["count_queries"] = [
                    asdict(check_capacity(capacity, **query)) if capacity is not None
                    else {"status": "capacity_unresolved"} for query in queries
                ]
        if calibrated:
            block, observed = measure_block(seed, fragments, window["copy_capacity"],
                                            result.inference, result.owners)
            if observed == "bounded_complete":
                blocks.append(block)
            else:
                status = observed
    if status != "bounded_complete":
        return {"local": local, "joint": {"status": status}}
    links = tuple(PairObservation(**row) for row in payload.get("links", ()))
    return {"local": local, "joint": asdict(solve_joint(blocks, marker, links))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(infer_panel(json.loads(args.input.read_text())), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
