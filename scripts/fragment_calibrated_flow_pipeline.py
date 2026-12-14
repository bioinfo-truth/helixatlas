"""JSON entry for joined windows and calibrated genome/copy interpretation."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from helixatlas_path.solver import PairObservation
from scripts.fragment_calibrated_flow import Calibration, Region, check_flow_allocation, fit_calibrated_flow
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_window_join import join_windows


def _calibration(payload):
    if payload is None:
        return None
    regions = tuple(Region(**(region | {"starts": tuple(region["starts"]), "sites": tuple(region["sites"])}))
                    for region in payload.get("regions", ()))
    return Calibration(tuple(tuple(starts) for starts in payload.get("marker_starts", ())),
                       tuple(payload.get("marker_ids", ())), tuple(payload.get("flow_ids", ())),
                       regions, payload.get("marker_yield", 1))


def infer_panel(payload):
    windows = [(PairObservation(**window["seed"]), (PairObservation(**row) for row in window["fragments"]),
                GrowthConfig(**window.get("growth", {}))) for window in payload["windows"]]
    joined = join_windows(windows, **payload.get("limits", {}))
    fitted = fit_calibrated_flow(joined, _calibration(payload.get("calibration")),
                                 budget=payload.get("genome_budget", 500_000))
    counts = []
    for query in payload.get("allocation_queries", ()):
        frame = next((frame for frame in fitted.frames if frame.translation == query["translation"]), None)
        number = query["alternative"]
        if frame is None or type(number) is not int or not 0 <= number < len(frame.alternatives):
            counts.append("explanation_unresolved")
        else:
            required = {}
            for row in query["counts"]:
                key = row["group"], tuple(row["starts"])
                if key in required:
                    raise ValueError("a group placement can be specified once per query")
                required[key] = row["amount"]
            counts.append(check_flow_allocation(frame, frame.alternatives[number], required))

    local = {}
    for seed, fit in zip(joined.seeds, joined.local):
        growth = fit.inference.growth
        local[seed] = {"status": growth.status, "owners": fit.owners, "partial_anchors": growth.partial,
                       "placements": [{"layout": asdict(layout), "proofs": [asdict(p) for p in proofs]}
                                      for layout, proofs in growth.proofs.items()]}
    local_frames = [{"translation": frame.translation,
                     "starts": {g.members[0]: [p.starts for p in g.layouts] for g in frame.allocation.groups},
                     "sites": frame.fit.sites, "minimum_local_paths": frame.fit.minimum_paths,
                     "layers": [{"site": layer.site, "arcs": [(before, column, after)
                                                               for (before, column), after in layer.arcs.items()]}
                                for layer in frame.fit.layers]} for frame in joined.frames]
    return {"local": {"status": joined.status, "owners": joined.owners, "visibility": joined.visibility,
                      "windows": local, "frames": local_frames, "bridge": joined.bridge},
            "genome_copy": asdict(fitted), "allocation_decisions": counts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(infer_panel(json.loads(args.input.read_text())), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
