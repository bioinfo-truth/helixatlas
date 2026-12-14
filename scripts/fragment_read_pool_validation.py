"""Audit automatic fragment recruitment and calibrated roles from a mixed pool."""

from __future__ import annotations

import argparse
from dataclasses import replace
from itertools import chain, combinations
import json
from random import Random

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_calibrated_flow import fit_calibrated_flow
from scripts.fragment_calibrated_flow_validation import CASES, fixture, genome_set, physical_oracle
from scripts.fragment_read_pool import PoolRead, SamplingRule, infer_read_pool
from scripts.fragment_window_join import join_windows
from scripts.fragment_window_join_validation import CONFIG, panel


SEEDS = (12401, 12402, 12403, 12404, 12405, 12406)
DEPTHS = (2_000, 20_000, 200_000)


def mixed(number, case):
    inputs, calibration, delta, raw = fixture(number, case)
    observed = {row.pair_id: row for _, rows, _ in inputs for row in rows}
    measured = set(calibration.marker_ids) | set(calibration.flow_ids)
    rows = tuple(PoolRead(row, "measured" if name in measured else "context") for name, row in observed.items())
    rng = Random(number + 9_000)
    unattached = PairObservation("off_region", *("".join(rng.choices("ACGT", k=40)) for _ in range(2)))
    incompatible = PairObservation("wrong_insert", observed["repeat_0"].r1, reverse_complement(raw[145:185]))
    design = SamplingRule(calibration.marker_starts, calibration.regions, calibration.marker_yield, "measured")
    return inputs, calibration, delta, raw, (*rows, PoolRead(incompatible, "context"), PoolRead(unattached, "context")), design


def placements(frame):
    return {name: {layout.starts for layout in group.layouts} for group in frame.allocation.groups for name in group.members}


def local_paths(fit):
    return {paths for paths in combinations(("AA", "AG", "GA", "GG"), fit.minimum_paths)
            if fit.accepts_minimum(paths)}


def small(number, case, controls=False):
    inputs, calibration, delta, raw, rows, design = mixed(number, case)
    seeds = tuple(seed for seed, _, _ in inputs)
    baseline = join_windows(inputs)
    result = infer_read_pool(seeds, rows, CONFIG, sampling_rule=design)
    assert result.status == "bounded_complete" and result.calibration_status == "inferred_from_layouts"
    assert result.unrecruited == ("off_region",) and result.pool_molecules == len(rows)
    assert len(result.frame_support) == 1 and result.frame_support[0].translation == delta
    assert result.frame_support[0].reciprocal
    new, old = result.joined.frames[0], baseline.frames[0]
    assert new.translation == old.translation == delta and result.joined.bridge is None
    assert new.fit.sites == old.fit.sites and local_paths(new.fit) == local_paths(old.fit)
    old_placements, new_placements = placements(old), placements(new)
    assert {name: new_placements[name] for name in old_placements} == old_placements
    assert new_placements["wrong_insert"] == set() and not new_placements["gap"]
    assert all({mate for mate, _ in view.inference.growth.partial["wrong_insert"]} == {0, 1}
               for view in result.joined.local)

    for which, ids in (("marker", calibration.marker_ids), ("flow", calibration.flow_ids)):
        actual = {name for group in result.inferred_roles if group.roles == (which,) for name in group.members}
        assert actual == set(ids)
    assert result.genome_copy.status == "bounded_complete"
    fitted = genome_set(result.genome_copy.frames[0])
    assert fitted == genome_set(fit_calibrated_flow(baseline, calibration).frames[0])
    assert fitted == physical_oracle(inputs, calibration, raw)

    details = {}
    if controls:
        reordered = infer_read_pool(tuple(reversed(seeds)), (*reversed(rows), rows[0]), CONFIG, sampling_rule=design)
        assert reordered.pool_molecules == result.pool_molecules
        assert reordered.genome_copy == result.genome_copy and reordered.frame_support == result.frame_support
        try:
            infer_read_pool(seeds, (*rows, replace(rows[0], library="different")), CONFIG)
        except ValueError as error:
            assert "conflicting content or library" in str(error)
        else:
            raise AssertionError("conflicting library for a physical ID")
        limited = infer_read_pool(seeds, rows, CONFIG, sampling_rule=design, genome_budget=1)
        assert limited.genome_copy.status == "resource_unresolved" and limited.joined.frames == result.joined.frames
        assert infer_read_pool(seeds, rows, CONFIG, discovery_budget=1).status == "resource_unresolved"
        guarded = infer_read_pool(seeds, rows, CONFIG, discovery_budget=result.discovery_operations + 1)
        assert guarded.status == "resource_unresolved" and guarded.joined.frames == result.joined.frames
        stage_one = infer_read_pool(seeds, rows, CONFIG)
        assert stage_one.joined.frames == result.joined.frames and stage_one.genome_copy.status == "genome_copy_unresolved"
        mixed_roles = replace(design, marker_starts=(*design.marker_starts, design.regions[2].starts),
                              regions=(*design.regions[:2], design.regions[3]))
        unresolved = infer_read_pool(seeds, rows, CONFIG, sampling_rule=mixed_roles)
        assert unresolved.calibration_status == "sampling_role_unresolved"
        assert unresolved.genome_copy.status == "genome_copy_unresolved" and unresolved.joined.frames == result.joined.frames
        assert any(group.roles == ("flow", "marker") and "flow_repeat_0" in group.members
                   for group in unresolved.inferred_roles)
        missing = tuple(replace(record, library="measured") if record.pair.pair_id == "off_region" else record
                        for record in rows)
        incomplete = infer_read_pool(seeds, missing, CONFIG, sampling_rule=design)
        assert incomplete.calibration_status == "sampling_role_unresolved"
        assert ("off_region",) in {group.members for group in incomplete.inferred_roles
                                   if group.roles == ("placement_unresolved",)}
        # These are technical context replays at the same capture layout; the
        # homogeneous-pool control supplies just the calibrated samples there.
        context_at_capture = {"path_24", "rare_124", "rare_244", "repeat_0", "gap", "wrong_insert", "off_region"}
        no_library = tuple(PoolRead(record.pair) for record in rows if record.pair.pair_id not in context_at_capture)
        homogeneous = infer_read_pool(seeds, no_library, CONFIG, sampling_rule=replace(design, measured_library=None))
        assert homogeneous.calibration_status == "inferred_from_layouts"
        assert genome_set(homogeneous.genome_copy.frames[0]) == fitted
        details = {"replay_and_order": True, "library_conflict_rejected": True, "placement_role_ambiguity_retained": True,
                   "unplaced_measured_ID_retained": True, "without_library_tags": True, "resource_controls": 3}
    return {"minimum_genomes": result.genome_copy.minimum_genomes, "equivalent_profiles": len(fitted),
            "genome_counts": sorted({len(row) for row in fitted}), "local_paths_equal": True,
            "repeat_decoy_partial_mates": 2, "isolated_pair_outside_windows": True,
            "derived_captured_molecules": len(calibration.flow_ids) + len(calibration.marker_ids), **details}


def repeat_only(number):
    rng = Random(number + 15_000)
    raw = [rng.choices("ACGT", k=180) for _ in range(2)]
    repeat_start = 50
    a, b = repeat_start - 2, repeat_start + 46
    raw[1][a:b] = raw[0][a:b]

    def pair(source, name, left, right):
        sequence = raw[source]
        return PairObservation(name, "".join(sequence[left:left + 40]),
                               reverse_complement("".join(sequence[right:right + 40])))

    x = repeat_start
    seeds = pair(0, "left", x - 18, 134), pair(1, "right", x + 20, 134)
    fragments = pair(0, "left_support", x - 31, x + 6), pair(1, "right_support", x - 2, x + 34), pair(0, "repeat", x, x + 2)
    config = replace(CONFIG, minimum_insert=42, maximum_insert=77, allowed_inserts=(42, 76, 77),
                     minimum_start=-90, maximum_start=90)
    result = infer_read_pool(seeds, map(PoolRead, fragments), config)
    assert result.status == "frame_evidence_unresolved"
    assert len(result.frame_support) == 1 and result.frame_support[0].translation == 38
    assert not result.frame_support[0].reciprocal and result.joined.frames and result.joined.bridge is None
    assert result.genome_copy.minimum_genomes is None and result.genome_copy.status == "genome_copy_unresolved"
    return {"repeat_only_translation_kept_conditional": 38, "genome_copy_unresolved": True}


def record(result):
    joined = result.joined
    return {"physical_molecules": result.pool_molecules, "sequence_groups": result.sequence_groups,
            "unrecruited": len(result.unrecruited), "discovery_operations": result.discovery_operations,
            "evidence_operations": result.evidence_operations,
            "local_overlap_checks": sum(row.overlap_checks for row in joined.local) + joined.closure_checks,
            "join_operations": joined.join_operations, "genome_operations": result.genome_copy.operations,
            "index_seconds": result.index_seconds, "discovery_seconds": result.discovery_seconds,
            "join_seconds": result.join_seconds, "calibration_seconds": result.calibration_seconds,
            "genome_seconds": result.genome_seconds}


def depth(number, count):
    inputs, _, delta, _, rows, design = mixed(number, "both")
    seeds = tuple(seed for seed, _, _ in inputs)
    repeat = next(row for row in rows if row.pair.pair_id == "repeat_0")
    off = next(row for row in rows if row.pair.pair_id == "off_region")
    added = (replace(off if i % 4 == 0 else repeat,
                     pair=replace((off if i % 4 == 0 else repeat).pair, pair_id=f"raw_{i:06}"))
             for i in range(count - len(rows)))
    result = infer_read_pool(seeds, chain(rows, added), CONFIG, sampling_rule=design)
    assert result.status == "bounded_complete" and result.pool_molecules == count
    assert result.genome_copy.status == "bounded_complete" and result.joined.frames[0].translation == delta
    assert len(result.genome_copy.frames[0].alternatives) == 28
    assert sum(len(ids) for ids in result.joined.owners.values()) + len(result.unrecruited) == count
    rare = {"rare_124", "rare_244"}
    assert rare <= {name for head, members in result.joined.owners.items()
                    if result.joined.visibility[head] == ("left", "right") for name in members}
    assert rare <= {name for group in result.joined.frames[0].allocation.groups if group.layouts for name in group.members}
    return record(result)


def structure(number, copies=2, extra_sites=()):
    seeds, views, _, delta, repeats, raw = panel(number, copies)
    rows = {row.pair_id: row for view in views for row in view}
    for site in extra_sites:
        a, b = site - 20, site + 16
        variation = "A" if raw[site] != "A" else "G"
        added = PairObservation(f"new_branch_{site}", raw[a:site] + variation + raw[site + 1:a + 40],
                                reverse_complement(raw[b:b + 40]))
        rows[added.pair_id] = added
    repeat = rows["repeat_0"]
    depth_rows = (replace(repeat, pair_id=f"raw_{i:06}") for i in range(2_000 - len(rows)))
    result = infer_read_pool(seeds, map(PoolRead, chain(rows.values(), depth_rows)), CONFIG)
    assert result.status == "bounded_complete" and result.joined.frames[0].translation == delta
    frame = result.joined.frames[0]
    assert frame.fit.sites == tuple(sorted((124, 244, *extra_sites)))
    assert placements(frame)["repeat_0"] == {(start, start + 2) for start in repeats}
    return record(result) | {"repeated_positions": copies, "branch_sites": len(frame.fit.sites),
                             "minimum_local_paths": frame.fit.minimum_paths}


def run(pilot):
    seeds = (12391,) if pilot else SEEDS
    cases = {str(n): {case: small(n, case, controls=(n == seeds[0] and case == "two")) for case in CASES} for n in seeds}
    depths = [depth(seeds[0], n) for n in (DEPTHS[:1] if pilot else DEPTHS)]
    categories = ("sequence_groups", "discovery_operations", "evidence_operations", "local_overlap_checks",
                  "join_operations", "genome_operations")
    assert len({tuple(row[key] for key in categories) for row in depths}) == 1
    repeats = [structure(seeds[-1], copies) for copies in ((2, 3) if pilot else (2, 3, 4))]
    branches = [structure(seeds[-1], extra_sites=sites) for sites in ((148,), (148, 268))]
    return {"small": cases, "depth": depths, "repeats": repeats, "branches": branches,
            "repeat_only_control": repeat_only(seeds[0])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), sort_keys=True, indent=2))
