"""JSON entry point for concurrent local explanations of two paired seed windows."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from helixatlas_path.solver import PairObservation
from scripts.fragment_allocation import check_counts
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_window_join import join_windows


def infer_panel(payload):
    windows = [(PairObservation(**window["seed"]), (PairObservation(**row) for row in window["fragments"]),
                GrowthConfig(**window.get("growth", {}))) for window in payload["windows"]]
    result = join_windows(windows, **payload.get("limits", {}))
    local = {}
    for name, fit in zip(result.seeds, result.local):
        growth = fit.inference.growth
        local[name] = {
            "status": growth.status,
            "owners": fit.owners,
            "partial_anchors": growth.partial,
            "placements": [{"layout": asdict(layout), "proofs": [asdict(proof) for proof in proofs]}
                           for layout, proofs in growth.proofs.items()],
        }
    frames = []
    for frame in result.frames:
        fit = frame.fit
        frames.append({
            "translation": frame.translation,
            "allocations": {group.members[0]: [asdict(layout) for layout in group.layouts]
                            for group in frame.allocation.groups},
            "sites": fit.sites,
            "minimum_paths": fit.minimum_paths,
            "layers": [{"site": layer.site, "arcs": [(before, column, after)
                                                     for (before, column), after in layer.arcs.items()]}
                       for layer in fit.layers],
            "count_decisions": [asdict(check_counts(frame.allocation, {int(pos): n for pos, n in query.items()}))
                                for query in payload.get("count_queries", ())],
        })
    return {"status": result.status, "seeds": result.seeds, "owners": result.owners,
            "visibility": result.visibility, "local": local, "frames": frames, "bridge": result.bridge,
            "genome_copy_status": "genome_copy_unresolved",
            "work": {"overlap_checks": sum(row.overlap_checks for row in result.local) + result.closure_checks,
                     "recognition_operations": sum(row.inference.growth.operations for row in result.local)
                     + result.closure_operations, "join_operations": result.join_operations,
                     "registration_seconds": result.registration_seconds,
                     "recognition_seconds": result.recognition_seconds, "join_seconds": result.join_seconds}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(infer_panel(json.loads(args.input.read_text())), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
