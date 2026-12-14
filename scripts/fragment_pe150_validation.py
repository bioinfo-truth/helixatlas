"""PE150 acceptance panel for the multi-seed ideal inference entry point."""

from __future__ import annotations

from dataclasses import replace
from itertools import chain, combinations
from random import Random
from time import perf_counter

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_calibrated_flow import Region, check_flow_allocation
from scripts.fragment_calibrated_flow_validation import CASES, genome_set
from scripts.fragment_engine_validation import proof_audit
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_ideal_validation import atoms_from_raw, role_oracle
from scripts.fragment_joint_roles import fit_joint_roles
from scripts.fragment_multi_seed import DEFAULT_READ_LENGTH, Pose, _swap, infer_multi_seed
from scripts.fragment_read_pool import PoolRead, SamplingRule


LENGTH = DEFAULT_READ_LENGTH
SEEDS = (12601, 12602, 12603, 12604, 12605, 12606)
SITES = (496, 976)
REPEATS = (304, 784)
DEPTHS = (2_000, 20_000, 200_000)
STARTS = (1, 4, 8, 16)
GROWTH = GrowthConfig(overlap=48, minimum_insert=158, maximum_insert=630, allowed_inserts=(158, 214, 294, 630),
                      minimum_start=-600, maximum_start=600, maximum_hops=40, budget=3_000_000)


def paired(raw, name, a, b, alternate=None):
    left = raw[a:a + LENGTH]
    if alternate is not None:
        site, allele = alternate
        assert a <= site < a + LENGTH
        left = left[:site - a] + allele + left[site - a + 1:]
    return PairObservation(name, left, reverse_complement(raw[b:b + LENGTH]))


def fixture(number, case, four=False):
    units, dosage, repeat_count, linked = CASES["one" if case == "mixed" else case]
    rng = Random(number)
    raw = rng.choices("ACGT", k=3400)
    motif = rng.choices("ACGT", k=166)
    for start in REPEATS:
        raw[start:start + len(motif)] = motif
    for site in SITES:
        raw[site] = "A"
    raw = "".join(raw)

    seed_specs = [("left", 0, 2720, case == "both_linked"), ("middle", 648, 2540, True)]
    if four:
        seed_specs.append(("near_right", 1128, 2520, False))
    seed_specs.append(("right", 1320, 2960, four))
    seeds = tuple(_swap(row) if swapped else row for name, a, b, swapped in seed_specs
                  for row in (paired(raw, name, a, b),))
    poses = tuple(Pose(name, swapped, a) for name, a, _, swapped in seed_specs)
    support = [paired(raw, "lead", 0, 64), *(paired(raw, f"path_{a}", a, a + 144) for a in range(0, 1249, 96))]
    support.extend(paired(raw, f"rare_{s}", s - 80, s + 64, (s, "G")) for s in SITES)
    common = paired(raw, "repeat_0", REPEATS[0], REPEATS[0] + 8)
    support.extend((common, paired(raw, "repeat_1", REPEATS[0] + 4, REPEATS[0] + 12)))
    support.append(PairObservation("wrong_insert", common.r1, reverse_complement(raw[580:580 + LENGTH])))
    support.append(PairObservation("off_region", *("".join(rng.choices("ACGT", k=LENGTH)) for _ in range(2))))
    if linked:
        support.append(paired(raw, "link", SITES[0] - 80, SITES[1] - 80))

    measured = [paired(raw, f"marker_{i}", 96, 240) for i in range(units)]
    for label, site in zip(("left", "right"), SITES, strict=True):
        measured.extend(paired(raw, f"flow_{label}_{allele}_{i}", site - 80, site + 64, (site, allele))
                        for allele in "AG" for i in range(dosage))
    measured.extend(replace(common, pair_id=f"flow_repeat_{i}") for i in range(repeat_count))
    reads = tuple(chain((PoolRead(row, "context") for row in support),
                        (PoolRead(row, "measured") for row in measured)))
    regions = tuple(Region(label, (site - 80, site + 64), (site,), 2)
                    for label, site in zip(("left", "right"), SITES, strict=True)) + tuple(
                        Region(f"repeat_{i}", (start, start + 8), (start + 75,), 2)
                        for i, start in enumerate(REPEATS))
    marker = ((96, 240),)
    if case == "mixed":
        marker += (regions[2].starts,)
        regions = (*regions[:2], regions[3])
    return seeds, reads, SamplingRule(marker, regions, measured_library="measured"), poses, raw


def audit(number, case, controls=False):
    seeds, reads, rule, poses, raw = fixture(number, case, four=case in {"both", "both_linked"})
    local = infer_multi_seed(seeds, reads, GROWTH)
    assert local.read_length == 150 and local.status == "bounded_complete" and len(local.frames) == 1
    frame = local.frames[0]
    assert frame.poses == poses and frame.bridge is None and frame.fit.sites == SITES
    assert not any(row.supported for row in local.offsets if row.left[0] == "left" and row.right[0] == "right")
    assert any(row.supported for row in local.offsets if row.left[0] == "left" and row.right[0] == "middle")
    expected = atoms_from_raw(raw, reads, length=LENGTH, sites=SITES, growth=GROWTH)
    found = {name: {p.starts for p in group.layouts} for group in frame.allocation.groups for name in group.members}
    assert found == {name: set(placements) for name, placements in expected.items()}
    assert len(found) == len(reads) and not found["wrong_insert"] and not found["off_region"]
    assert all(source for _, _, source in frame.sources)
    roots = {seed.pair_id: seed for seed in seeds}
    for view in local.views:
        if view.status == "bounded_complete":
            root = roots[view.seed]
            proof_audit(view.growth.inference.growth, _swap(root) if view.swapped else root, GROWTH)
    paths = {combo for combo in combinations(("AA", "AG", "GA", "GG"), frame.fit.minimum_paths)
             if frame.fit.accepts_minimum(combo)}
    assert paths == ({("AA", "GG")} if case.endswith("linked") else {("AA", "GG"), ("AG", "GA")})

    flow = fit_joint_roles(local, rule)
    assert flow.status == "bounded_complete" and len(flow.frames) == 1
    interpretation = flow.frames[0]
    recovered = genome_set(interpretation)
    assert recovered == role_oracle(reads, expected, rule)
    counts = {len(g) for g in recovered}
    assert counts == ({1} if case == "one" else {1, 2} if case.startswith("both") else {2})
    if case == "mixed":
        assert interpretation.marker_bounds == (1, 4)
        for alternative in interpretation.alternatives:
            assert sum(genome.weight for genome in alternative.genomes) == 2
            for amount in range(4):
                query = {("flow_repeat_0", (REPEATS[0], REPEATS[0] + 8)): amount}
                assert (check_flow_allocation(interpretation, alternative, query) == "feasible") == (amount == 1)

    if controls:
        replay = infer_multi_seed(tuple(reversed(seeds)), (*reversed(reads), reads[0]), GROWTH)
        assert replay.frames == local.frames and replay.owners == local.owners
        assert fit_joint_roles(replay, rule) == flow
        for cuts in ({"discovery_budget": 1}, {"coordinate_budget": 1}, {"boundary_budget": 1}):
            assert infer_multi_seed(seeds, reads, GROWTH, **cuts).status == "resource_unresolved"
        assert fit_joint_roles(local, rule, budget=1).status == "resource_unresolved"
        assert fit_joint_roles(local).status == "genome_copy_unresolved"
        assert fit_joint_roles(local, replace(rule, measured_library="missing")).status == "genome_copy_unresolved"
        short = replace(reads[0], pair=replace(reads[0].pair, r2=reads[0].pair.r2[:-1]))
        try:
            infer_multi_seed(seeds, (short, *reads[1:]), GROWTH)
        except ValueError as exc:
            assert "two 150 bp reads" in str(exc)
        else:
            raise AssertionError("mixed lengths passed PE150 validation")
    return recovered, {"poses": [(p.seed, p.swapped, p.start) for p in frame.poses], "local_combinations": len(paths),
                       "minimum_genomes": flow.minimum_genomes, "genome_numbers": sorted(counts),
                       "genome_copy_combinations": len(recovered), "marker_bounds": interpretation.marker_bounds,
                       "marker_counts": sorted({sum(genome.weight for genome in row.genomes)
                                                for row in interpretation.alternatives}), "extra_controls": controls}


def repeat_only(number):
    rng = Random(number + 20_000)
    a, b = (rng.choices("ACGT", k=1100) for _ in range(2))
    b[192:374] = a[192:374]
    left, right = "".join(a), "".join(b)
    seeds = paired(left, "left", 128, 760), paired(right, "right", 280, 760)
    reads = (paired(left, "left_support", 76, 224), paired(right, "right_support", 192, 336),
             paired(left, "repeat", 200, 208))
    growth = replace(GROWTH, maximum_insert=298, allowed_inserts=(158, 294, 298))
    local = infer_multi_seed(seeds, map(PoolRead, reads), growth)
    assert local.status == "frame_evidence_unresolved" and not local.frames
    assert [(row.offset, row.supported) for row in local.offsets] == [(152, False)]
    return {"conditional_shift": 152, "status": local.status}


def scale(number, count, starts=0, extra=()):
    seeds, reads, rule, poses, raw = fixture(number, "both", four=True)
    common = next(row for row in reads if row.pair.pair_id == "repeat_0")
    types = tuple(PoolRead(paired(raw, f"start_{a}", a, a + 144), "context") for a in range(8, 8 + starts)) or (common,)
    branches = tuple(PoolRead(paired(raw, f"branch_{site}", site - 80, site + 64,
                                    (site, "G" if raw[site] == "A" else "A")), "context") for site in extra)
    depth = (replace(types[i % len(types)], pair=replace(types[i % len(types)].pair, pair_id=f"dense_{i:06}"))
             for i in range(count - len(reads) - len(branches)))
    local = infer_multi_seed(seeds, chain(reads, branches, depth), GROWTH)
    assert local.status == "bounded_complete" and len(local.frames) == 1 and local.frames[0].poses == poses
    assert local.frames[0].fit.sites == tuple(sorted((*SITES, *extra)))
    assert sum(map(len, local.owners.values())) == count
    started = perf_counter()
    flow = fit_joint_roles(local, rule if not starts and not extra else None)
    seconds = perf_counter() - started
    if not starts and not extra:
        assert flow.status == "bounded_complete" and len(flow.frames[0].alternatives) == 28
    return {"molecules": count, "sequence_groups": len(local.owners), "added_start_groups": starts,
            "branch_sites": len(local.frames[0].fit.sites), "search_operations": local.search_operations,
            "overlap_checks": local.overlap_checks, "coordinate_operations": local.coordinate_operations,
            "genome_operations": flow.operations, "index_seconds": local.index_seconds,
            "recognition_seconds": local.recognition_seconds, "local_solve_seconds": local.solve_seconds,
            "genome_seconds": seconds}


def run(pilot):
    seeds = (12591,) if pilot else SEEDS
    small = {}
    for seed in seeds:
        cases = {case: audit(seed, case, controls=(seed == seeds[0] and case == "two")) for case in (*CASES, "mixed")}
        for case in ("two", "both"):
            assert cases[case + "_linked"][0] < cases[case][0]
        assert [len(cases[name][0]) for name in ("one", "two", "two_linked", "both", "both_linked", "mixed")] == [2, 2, 1, 28, 22, 2]
        small[str(seed)] = {name: values for name, (_, values) in cases.items()}
    coverage = [scale(seeds[0], n) for n in (DEPTHS[:1] if pilot else DEPTHS)]
    counters = ("sequence_groups", "search_operations", "overlap_checks", "coordinate_operations", "genome_operations")
    assert len({tuple(row[key] for key in counters) for row in coverage}) == 1
    diversity = [scale(seeds[-1], 2_000, starts=n) for n in (STARTS[:2] if pilot else STARTS)]
    structure = [scale(seeds[-1], 2_000, extra=sites) for sites in ((592,), (592, 1072))]
    return {"read_length": LENGTH, "small": small, "repeat_only": repeat_only(seeds[0]), "depth": coverage,
            "start_diversity": diversity, "branch_structure": structure}
