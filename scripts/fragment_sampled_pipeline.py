"""JSON entry for PE150 inference with bounded sampling-rate uncertainty."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from helixatlas_path.solver import PairObservation
from scripts.fragment_calibrated_flow import Region
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_multi_seed import DEFAULT_READ_LENGTH, infer_multi_seed
from scripts.fragment_quality_flow import infer_quality_flow
from scripts.fragment_read_pool import PoolRead, SamplingRule
from scripts.fragment_sampled_flow import SamplingDesign, check_sampled_allocation, fit_sampled_flow


def _strip_audit(flow):
    for frame in flow["frames"]:
        del frame["single_genome_checks"]


def infer_panel(payload):
    seeds = tuple(PairObservation(**seed) for seed in payload["seeds"])
    reads = (PoolRead(PairObservation(**{key: val for key, val in row.items() if key != "library"}), row.get("library", ""))
             for row in payload["reads"])
    growth = GrowthConfig(**payload.get("growth", {}))
    rule = None
    if (fields := payload.get("sampling_rule")) is not None:
        regions = tuple(Region(**(row | {"starts": tuple(row["starts"]), "sites": tuple(row["sites"])}))
                        for row in fields.get("regions", ()))
        rule = SamplingRule(tuple(tuple(starts) for starts in fields.get("marker_starts", ())), regions,
                            fields.get("marker_yield", 1), fields.get("measured_library"))
    design = None
    if (fields := payload.get("sampling")) is not None:
        design = SamplingDesign(**(fields | {"unit_bounds": tuple(fields["unit_bounds"]),
                                            "marker_rate": tuple(fields["marker_rate"]),
                                            "region_rates": {name: tuple(rate) for name, rate in fields["region_rates"].items()}}))
    limits = dict(payload.get("limits", {}))
    joint = payload.get("joint_occurrences", limits.get("joint_occurrences", False))
    if type(joint) is not bool:
        raise ValueError("joint_occurrences must be a boolean")
    limits["joint_occurrences"] = joint
    budget = payload.get("genome_budget", 1_000_000)
    quality = None
    if payload.get("quality") is not None:
        quality_options = payload["quality"] | {"audit_single": joint}
        checked = infer_quality_flow(seeds, reads, growth, rule=rule, design=design, limits=limits,
                                     genome_budget=budget, **quality_options)
        local, flow = checked.local, checked.genome_copy
        quality = {"status": checked.status, "deferred_ids": checked.deferred, "uncertain_seeds": checked.uncertain_seeds,
                   "frames": [asdict(frame) for frame in checked.frames], "verification_operations": checked.verification_operations,
                   "literal_minimum": checked.literal_minimum,
                   "substitution_checks": [asdict(trial) for trial in checked.substitution_checks]}
        if not joint:
            for trial in quality["substitution_checks"]:
                _strip_audit(trial["alternative"])
    else:
        local = infer_multi_seed(seeds, reads, growth, **limits)
        flow = fit_sampled_flow(local, rule, design, budget=budget, audit_single=joint)
    decisions = []
    for query in payload.get("allocation_queries", ()):
        frame, model = query["frame"], query["alternative"]
        if (type(frame) is not int or type(model) is not int or not 0 <= frame < len(flow.frames)
                or not 0 <= model < len(flow.frames[frame].alternatives)):
            decisions.append("explanation_unresolved")
            continue
        required = {(row["group"], tuple(row["starts"])): row["amount"] for row in query["counts"]}
        if len(required) != len(query["counts"]):
            raise ValueError("each layout can be specified once in a count query")
        record = flow.frames[frame]
        decisions.append(check_sampled_allocation(record, record.alternatives[model], required))

    windows = []
    for view in () if local is None else local.views:
        growth = view.growth.inference.growth
        windows.append({"seed": view.seed, "swapped": view.swapped, "status": view.status,
                        "partial_anchors": growth.partial, "owners": view.growth.owners,
                        "placements": [{"layout": asdict(layout), "proofs": [asdict(p) for p in proofs]}
                                       for layout, proofs in growth.proofs.items()]})
        if joint:
            windows[-1]["capacity_mode"] = view.growth.capacity_mode
    frames = [{"poses": [asdict(pose) for pose in frame.poses], "status": frame.status, "bridge": frame.bridge,
               "sources": frame.sources,
               "placement_starts": {group.members[0]: [layout.starts for layout in group.layouts]
                                    for group in frame.allocation.groups},
               "sites": None if frame.fit is None else frame.fit.sites,
               "layers": [] if frame.fit is None else [
                   {"site": layer.site, "arcs": [(before, column, after) for (before, column), after in layer.arcs.items()]}
                   for layer in frame.fit.layers]} for frame in (() if local is None else local.frames)]
    local_result = {"status": quality["status"] if local is None else local.status,
                    "read_length": DEFAULT_READ_LENGTH if local is None else local.read_length,
                    "owners": {} if local is None else local.owners, "windows": windows,
                    "offsets": [] if local is None else [asdict(row) for row in local.offsets], "frames": frames}
    result = {"local": local_result, "sampling": asdict(design) if design is not None else None,
              "genome_copy": asdict(flow), "allocation_decisions": decisions}
    if not joint:
        _strip_audit(result["genome_copy"])
    else:
        result["sampling_rule"] = asdict(rule) if rule is not None else None
        local_result["seed_replays"] = () if local is None else local.seed_replays
    if quality is not None:
        result["quality"] = quality
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(infer_panel(json.loads(args.input.read_text())), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
