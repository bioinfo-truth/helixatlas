"""JSON entry point for exact trajectory-shared fragment inference."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from helixatlas_path.solver import PairObservation
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_joint_flow import measure_block, solve_joint
from scripts.fragment_pipeline import local_record
from scripts.fragment_trajectory import infer_trajectory


def infer_panel(payload):
    windows = payload["windows"]
    if not windows:
        raise ValueError("at least one seed window is required")
    local, blocks = {}, []
    marker = payload.get("marker_flow")
    calibrated = marker is not None and all("copy_capacity" in window for window in windows)
    flow_status = "bounded_complete" if calibrated else "genome_copy_unresolved"
    for window in windows:
        seed = PairObservation(**window["seed"])
        if seed.pair_id in local:
            raise ValueError("seed window identifiers must be unique")
        fragments = tuple(PairObservation(**row) for row in window["fragments"])
        trajectory = infer_trajectory(seed, fragments, GrowthConfig(**window.get("growth", {})))
        inference = trajectory.inference
        local[seed.pair_id] = local_record(inference) | {
            "owner_groups": trajectory.owners, "recognition_mode": trajectory.mode,
            "overlap_checks": trajectory.placement_checks,
        }
        if calibrated:
            block, status = measure_block(seed, fragments, window["copy_capacity"], inference, trajectory.owners)
            if status == "bounded_complete":
                blocks.append(block)
            else:
                flow_status = status
    if flow_status != "bounded_complete":
        return {"local": local, "joint": {"status": flow_status}}
    links = tuple(PairObservation(**row) for row in payload.get("links", ()))
    return {"local": local, "joint": asdict(solve_joint(blocks, marker, links))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="JSON seed windows and raw paired fragments")
    options = parser.parse_args()
    print(json.dumps(infer_panel(json.loads(options.input.read_text())), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
