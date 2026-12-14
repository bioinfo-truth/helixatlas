"""JSON entry point for the bounded fragment-first ideal inference engine."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from helixatlas_path.solver import PairObservation
from scripts.fragment_exact_depth import infer_exact_depth
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_inference_engine import infer_local
from scripts.fragment_joint_flow import measure_block, solve_joint


def local_record(inference):
    if not inference.explanations:
        return {"status": inference.status, "bridge": None, "partial_anchors": inference.growth.partial}
    return {
        "status": inference.status,
        "minimum_local_paths": inference.minimum_paths,
        "bridge": inference.growth.bridge,
        "partial_anchors": inference.growth.partial,
        "placements": [
            {"layout": asdict(layout), "proofs": [asdict(proof) for proof in proofs]}
            for layout, proofs in inference.growth.proofs.items()
        ],
        "explanations": [{
            "layouts": [asdict(layout) for layout in detail.scenario.layouts],
            "unresolved": sorted(detail.scenario.unresolved),
            "minimum_paths": detail.fit.minimum_paths,
            "sites": detail.fit.sites,
            "molecular_constraints": [asdict(constraint) for constraint in detail.constraints],
            "layers": [{"site": layer.site, "arcs": [[before, column, after]
                        for (before, column), after in layer.arcs.items()]} for layer in detail.fit.layers],
        } for detail in inference.explanations],
    }


def infer_panel(payload):
    windows = payload["windows"]
    if not windows:
        raise ValueError("at least one seed window is required")
    local, blocks = {}, []
    marker = payload.get("marker_flow")
    latent = marker is None or any("copy_capacity" not in window for window in windows)
    flow_status = "genome_copy_unresolved" if latent else "bounded_complete"
    for window in windows:
        seed = PairObservation(**window["seed"])
        if seed.pair_id in local:
            raise ValueError("seed window identifiers must be unique")
        fragments = tuple(PairObservation(**fragment) for fragment in window["fragments"])
        config = GrowthConfig(**window.get("growth", {}))
        owners = None
        if window.get("exact_depth", False):
            grouped = infer_exact_depth(seed, fragments, config)
            inference = grouped.inference
            owners = grouped.owners
            row = local_record(inference) if inference else {"status": grouped.status}
            row["owner_groups"] = owners
        else:
            inference = infer_local(seed, fragments, config)
            row = local_record(inference)
        local[seed.pair_id] = row
        if not latent:
            if inference is None:
                flow_status = row["status"]
                continue
            block, status = measure_block(seed, fragments, window["copy_capacity"], inference, owners)
            if status != "bounded_complete":
                flow_status = status
            else:
                blocks.append(block)
    if flow_status != "bounded_complete":
        return {"local": local, "joint": {"status": flow_status}}
    links = tuple(PairObservation(**fragment) for fragment in payload.get("links", ()))
    return {"local": local, "joint": asdict(solve_joint(blocks, marker, links))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="JSON seed windows and raw paired fragments")
    options = parser.parse_args()
    print(json.dumps(infer_panel(json.loads(options.input.read_text())), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
