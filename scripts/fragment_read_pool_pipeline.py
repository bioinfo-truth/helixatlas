"""Run fragment-local discovery and flow classification from a single read pool."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from helixatlas_path.solver import PairObservation
from scripts.fragment_calibrated_flow import Region
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_read_pool import PoolRead, SamplingRule, infer_read_pool


def infer_panel(payload):
    pooled = (PoolRead(PairObservation(**{k: v for k, v in row.items() if k != "library"}), row.get("library", ""))
              for row in payload["reads"])
    seeds = tuple(PairObservation(**seed) for seed in payload["seeds"])
    growth = GrowthConfig(**payload.get("growth", {}))
    raw_rule = payload.get("sampling_rule")
    rule = None
    if raw_rule is not None:
        regions = tuple(Region(**(row | {"starts": tuple(row["starts"]), "sites": tuple(row["sites"])}))
                        for row in raw_rule.get("regions", ()))
        rule = SamplingRule(tuple(tuple(starts) for starts in raw_rule.get("marker_starts", ())), regions,
                            raw_rule.get("marker_yield", 1), raw_rule.get("measured_library"))
    result = infer_read_pool(seeds, pooled, growth, sampling_rule=rule, **payload.get("limits", {}))
    joined = result.joined
    local = None
    if joined is not None:
        local = {"status": joined.status, "owners": joined.owners, "visibility": joined.visibility,
                 "windows": {}, "frames": [], "bridge": joined.bridge}
        for name, view in zip(joined.seeds, joined.local):
            growth = view.inference.growth
            local["windows"][name] = {"status": growth.status, "partial_anchors": growth.partial, "owners": view.owners,
                                      "placements": [{"layout": asdict(layout), "proofs": [asdict(p) for p in proofs]}
                                                     for layout, proofs in growth.proofs.items()]}
        for frame in joined.frames:
            local["frames"].append({"translation": frame.translation, "sites": frame.fit.sites,
                                    "minimum_paths": frame.fit.minimum_paths,
                                    "placements": {g.members[0]: [p.starts for p in g.layouts]
                                                   for g in frame.allocation.groups},
                                    "layers": [{"site": layer.site, "arcs": [(previous, column, after)
                                                                              for (previous, column), after in layer.arcs.items()]}
                                               for layer in frame.fit.layers]})
    return {"status": result.status, "pool_molecules": result.pool_molecules, "sequence_groups": result.sequence_groups,
            "unrecruited": result.unrecruited, "joined": local, "frame_support": [asdict(row) for row in result.frame_support],
            "calibration_status": result.calibration_status, "inferred_roles": [asdict(row) for row in result.inferred_roles],
            "genome_copy": asdict(result.genome_copy),
            "work": {"discovery_operations": result.discovery_operations, "evidence_operations": result.evidence_operations,
                     "local_overlap_checks": sum(view.overlap_checks for view in joined.local) + joined.closure_checks
                     if joined is not None else 0,
                     "join_operations": joined.join_operations if joined is not None else 0,
                     "index_seconds": result.index_seconds, "discovery_seconds": result.discovery_seconds,
                     "join_seconds": result.join_seconds, "calibration_seconds": result.calibration_seconds,
                     "genome_seconds": result.genome_seconds}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(infer_panel(json.loads(args.input.read_text())), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
