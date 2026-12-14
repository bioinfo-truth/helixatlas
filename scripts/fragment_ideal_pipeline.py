"""JSON entry for the bounded multi-seed ideal inference workflow."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from helixatlas_path.solver import PairObservation
from scripts.fragment_calibrated_flow import Region, check_flow_allocation
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_joint_roles import fit_joint_roles
from scripts.fragment_multi_seed import DEFAULT_READ_LENGTH, infer_multi_seed
from scripts.fragment_read_pool import PoolRead, SamplingRule


def infer_panel(payload):
    reads = (PoolRead(PairObservation(**{key: value for key, value in row.items() if key != "library"}),
                      row.get("library", "")) for row in payload["reads"])
    seeds = tuple(PairObservation(**row) for row in payload["seeds"])
    local = infer_multi_seed(seeds, reads, GrowthConfig(**payload.get("growth", {})),
                             read_length=payload.get("read_length", DEFAULT_READ_LENGTH), **payload.get("limits", {}))
    raw = payload.get("sampling_rule")
    rule = None
    if raw is not None:
        regions = tuple(Region(**(row | {"starts": tuple(row["starts"]), "sites": tuple(row["sites"])}))
                        for row in raw.get("regions", ()))
        rule = SamplingRule(tuple(tuple(starts) for starts in raw.get("marker_starts", ())), regions,
                            raw.get("marker_yield", 1), raw.get("measured_library"))
    flow = fit_joint_roles(local, rule, budget=payload.get("genome_budget", 1_000_000))
    decisions = []
    for request in payload.get("allocation_queries", ()):
        index, alternative = request["frame"], request["alternative"]
        if not (0 <= index < len(flow.frames) and 0 <= alternative < len(flow.frames[index].alternatives)):
            decisions.append("explanation_unresolved")
            continue
        required = {(row["group"], tuple(row["starts"])): row["amount"] for row in request["counts"]}
        if len(required) != len(request["counts"]):
            raise ValueError("each layout can be specified once in a count query")
        decisions.append(check_flow_allocation(flow.frames[index], flow.frames[index].alternatives[alternative], required))

    views = []
    for view in local.views:
        growth = view.growth.inference.growth
        views.append({"seed": view.seed, "swapped": view.swapped, "status": view.status, "owners": view.growth.owners,
                      "partial_anchors": growth.partial,
                      "placements": [{"layout": asdict(layout), "proofs": [asdict(proof) for proof in proofs]}
                                     for layout, proofs in growth.proofs.items()]})
    frames = []
    for frame in local.frames:
        record = {"poses": [asdict(pose) for pose in frame.poses], "status": frame.status, "sources": frame.sources,
                  "bridge": frame.bridge, "placements": {g.members[0]: [p.starts for p in g.layouts]
                                                         for g in frame.allocation.groups}}
        if frame.fit is not None:
            record.update({"sites": frame.fit.sites, "minimum_local_paths": frame.fit.minimum_paths,
                           "layers": [{"site": layer.site, "arcs": [(before, column, after)
                                                                     for (before, column), after in layer.arcs.items()]}
                                      for layer in frame.fit.layers]})
        frames.append(record)
    return {"local": {"status": local.status, "read_length": local.read_length,
                      "owners": local.owners, "views": views, "frames": frames,
                      "offsets": [asdict(row) for row in local.offsets]},
            "genome_copy": asdict(flow), "allocation_decisions": decisions,
            "work": {"search_operations": local.search_operations, "overlap_checks": local.overlap_checks,
                     "coordinate_operations": local.coordinate_operations, "index_seconds": local.index_seconds,
                     "recognition_seconds": local.recognition_seconds, "solve_seconds": local.solve_seconds}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(infer_panel(json.loads(args.input.read_text())), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
