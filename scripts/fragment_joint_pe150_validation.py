"""Stage 2 acceptance of local placements and calibrated genome/copy hypotheses."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict, replace
from functools import lru_cache
from itertools import combinations_with_replacement, product
import json
from time import perf_counter

from scipy.stats import poisson

from scripts.fragment_calibrated_flow import Region
from scripts.fragment_calibrated_flow_validation import genome_set
from scripts.fragment_ideal_validation import atoms_from_raw
from scripts.fragment_multi_seed import infer_multi_seed
from scripts.fragment_pe150_validation import GROWTH, LENGTH, SITES, fixture, paired
from scripts.fragment_phase_pe150_validation import (
    GROWTH as SINGLE_GROWTH, SITES as SINGLE_SITES, fixture as single_fixture, fragment, relative, variant,
)
from scripts.fragment_read_pool import PoolRead, SamplingRule
from scripts.fragment_sampled_flow import SamplingDesign, check_sampled_allocation, fit_sampled_flow
from scripts.fragment_sampled_pipeline import infer_panel


PILOT = 13391
HOLDOUT = range(13401, 13405)
DEPTHS = (2_000, 20_000, 200_000)
MARKER = (-1, "")


def independent_models(table, records, rule, design):
    """Enumerate every source model and its physical assignments from raw literal layouts."""
    capture = {region.starts: i for i, region in enumerate(rule.regions)}
    domain = [[set() for _ in region.sites] for region in rule.regions]
    observed = []
    for row in records:
        names = []
        for starts, atoms in table[row.pair.pair_id].items():
            terms = tuple((index, tuple((k, atoms[site]) for k, site in enumerate(region.sites) if site in atoms))
                          for index, region in enumerate(rule.regions))
            for index, term in terms:
                for offset, base in term:
                    domain[index][offset].add(base)
            cell = None
            if row.library == rule.measured_library:
                if starts in rule.marker_starts:
                    cell = MARKER
                elif starts in capture:
                    i = capture[starts]
                    cell = i, "".join(atoms[site] for site in rule.regions[i].sites)
            names.append((cell, terms))
        if names:
            observed.append(tuple(names))
        else:
            assert row.library != rule.measured_library
    states = [tuple("".join(parts) for parts in product(*(sorted(bases) for bases in region)))
              for region in domain]
    cells = tuple((i, state) for i, region in enumerate(states) for state in region)
    tail = design.alpha / (2 * (design.maximum_genomes + 1) * (len(cells) + 1))

    @lru_cache(maxsize=None)
    def band(cell, dosage):
        if not dosage:
            return 0, 0
        index, _ = cell
        if cell == MARKER:
            rate, scale = design.marker_rate, rule.marker_yield
        else:
            region = rule.regions[index]
            rate, scale = design.region_rates[region.name], region.yield_per_copy
        base = design.exposure * scale * dosage
        return int(poisson.ppf(tail, base * rate[0])), int(poisson.isf(tail, base * rate[1]))

    catalogs = [tuple(copies for size in range(region.minimum_copies, region.maximum_copies + 1)
                      for copies in combinations_with_replacement(alleles, size))
                for region, alleles in zip(rule.regions, states, strict=True)]
    profiles = tuple(product(*catalogs))
    models = set()
    for units in range(design.unit_bounds[0], design.unit_bounds[1] + 1):
        for expanded in combinations_with_replacement(profiles, units):
            sources = Counter(expanded)
            if len(sources) > design.maximum_genomes:
                continue
            dose = {profile: {MARKER: weight, **{
                cell: profile[cell[0]].count(cell[1]) * weight for cell in cells
            }} for profile, weight in sources.items()}
            caps = {(cell, profile): band(cell, n) for profile, per_cell in dose.items() for cell, n in per_cell.items()}
            margins = {cell: band(cell, sum(row[cell] for row in dose.values())) for cell in (MARKER, *cells)}
            choices = []
            for options in observed:
                allowed = set()
                for cell, requirements in options:
                    for profile in sources:
                        if all(not term or any(all(state[p] == base for p, base in term) for state in profile[i])
                               for i, term in requirements):
                            if cell is None:
                                allowed.add(None)
                            elif caps[cell, profile][1]:
                                allowed.add((cell, profile))
                choices.append(tuple(allowed))
                if not allowed:
                    break
            else:
                choices.sort(key=len)
                for assignment in product(*choices):
                    counts = Counter(assignment)
                    if not all(lo <= counts[lane] <= hi for lane, (lo, hi) in caps.items()):
                        continue
                    if all(lo <= sum(counts[cell, profile] for profile in sources) <= hi
                           for cell, (lo, hi) in margins.items()):
                        models.add(tuple(sorted((tuple(map("".join, profile)), weight)
                                                for profile, weight in sources.items())))
                        break
    return models


def rule_ab(weights, rule, *, copies=2, exposure=1):
    rule = replace(rule, regions=tuple(replace(region, maximum_copies=copies) for region in rule.regions[:2]))
    return rule, SamplingDesign(exposure, (weights, weights), (1, 1), {region.name: (1, 1) for region in rule.regions})


def raw_case(number, kind):
    case = {"one": "one", "two": "two", "equivalent": "both"}[kind]
    seeds, reads, rule, poses, raw = fixture(number, case, four=True)
    rule, design = rule_ab(1 if kind == "one" else 2, rule, copies=1 if kind == "two" else 2)
    local = infer_multi_seed(seeds, reads, GROWTH, joint_occurrences=True)
    assert local.status == "bounded_complete" and len(local.frames) == 1
    frame = local.frames[0]
    assert frame.poses == poses and frame.bridge is None and frame.fit.sites == SITES
    table = atoms_from_raw(raw, reads, length=LENGTH, sites=SITES, growth=GROWTH)
    actual = {name: {p.starts for p in group.layouts} for group in frame.allocation.groups for name in group.members}
    assert actual == {name: set(layouts) for name, layouts in table.items()}
    shared = sum(len(sources) > 1 for _, _, sources in frame.sources)
    assert shared and all(sources for _, _, sources in frame.sources)
    flow = fit_sampled_flow(local, rule, design, audit_single=True)
    expected = independent_models(table, reads, rule, design)
    found = genome_set(flow.frames[0])
    assert found == expected and flow.status == "bounded_complete"
    assert sorted({len(row) for row in found}) == {"one": [1], "two": [2], "equivalent": [1, 2]}[kind]
    if kind == "one":
        assert found == {((("AG", "AG"), 1),)}
    checks = flow.frames[0].single_genome_checks
    assert checks and any(check.status == "feasible" for check in checks) == (kind != "two")
    physical = [name for group in flow.frames[0].groups for name in group.members]
    assert len(physical) == len(set(physical)) == len(reads)
    assert fit_sampled_flow(local).status == "genome_copy_unresolved"
    assert fit_sampled_flow(local, rule, design, budget=1).minimum_genomes is None
    assert fit_sampled_flow(local, rule, design, budget=1).status == "resource_unresolved"
    if kind == "two":
        leader = reads[0]
        replay = infer_multi_seed(tuple(reversed(seeds)), (*reversed(reads), leader), GROWTH, joint_occurrences=True)
        assert replay.frames == local.frames and replay.owners == local.owners
        assert fit_sampled_flow(replay, rule, design, audit_single=True) == flow
        with_link = (*reads, PoolRead(paired(raw, "link", SITES[0] - 80, SITES[1] - 80), "context"))
        linked = infer_multi_seed(seeds, with_link, GROWTH, joint_occurrences=True)
        linked_flow = fit_sampled_flow(linked, rule, design, audit_single=True)
        linked_table = atoms_from_raw(raw, with_link, length=LENGTH, sites=SITES, growth=GROWTH)
        assert genome_set(linked_flow.frames[0]) == independent_models(linked_table, with_link, rule, design)
        narrowed = genome_set(linked_flow.frames[0])
        assert ((("A", "G"), 1), (("G", "A"), 1)) in found - narrowed
        assert ((("A", "A"), 1), (("G", "G"), 1)) in narrowed and narrowed < found
        assert linked_flow.minimum_genomes == 2 and linked.frames[0].bridge is None
    return {"minimum": flow.minimum_genomes, "hypotheses": len(found), "genome_counts": sorted({len(x) for x in found}),
            "shared_layouts": shared, "one_genome_checks": [asdict(check) for check in checks],
            "active_modes": [view.growth.capacity_mode for view in local.views if view.status == "bounded_complete"],
            **({"after_link": len(narrowed)} if kind == "two" else {})}


def single_seed(number):
    seed, rows, link, raw = single_fixture(number)
    marker = (428, 447)
    regions = tuple(Region(f"r{i}", relative((s - 120, s + 22)), relative((s,)), 2)
                    for i, s in enumerate(SINGLE_SITES))
    measured = [fragment(raw, f"marker_{i}", *marker) for i in range(2)]
    for s, allele in product(SINGLE_SITES, "AG"):
        measured.append(fragment(variant(raw, (s,), allele), f"flow_{s}_{allele}", s - 120, s + 22))
    pool = [PoolRead(row, "context") for row in (*rows, link)] + [PoolRead(row, "measured") for row in measured]
    rule = SamplingRule((relative(marker),), regions, measured_library="measured")
    design = SamplingDesign(1, (2, 2), (1, 1), {region.name: (1, 1) for region in regions})
    payload = {"joint_occurrences": True, "seeds": [asdict(seed)], "reads": [
        asdict(item.pair) | {"library": item.library} for item in pool
    ], "growth": asdict(SINGLE_GROWTH), "sampling_rule": asdict(rule), "sampling": asdict(design)}
    output = infer_panel(json.loads(json.dumps(payload)))
    local, joint = output["local"], output["genome_copy"]
    assert local["status"] == joint["status"] == "bounded_complete"
    assert local["windows"][0]["capacity_mode"] == "compressed"
    assert local["frames"][0]["bridge"] is None and joint["minimum_genomes"] == 1
    assert sorted(len(alt["genomes"]) for alt in joint["frames"][0]["alternatives"])[-1] == 2
    assert infer_panel(payload | {"sampling": None})["genome_copy"]["status"] == "genome_copy_unresolved"
    other = asdict(fragment(raw, "seed_extra", 410, 1240))
    two_seeds = infer_panel(payload | {"seeds": [asdict(seed), other]})
    assert two_seeds["local"]["status"] == "bounded_complete"
    assert all(window["capacity_mode"] == "compressed" for window in two_seeds["local"]["windows"]
               if window["status"] == "bounded_complete")
    sources = two_seeds["local"]["frames"][0]["sources"]
    assert any(len(witnesses) == 2 for _, _, witnesses in sources)
    two_frames = two_seeds["genome_copy"]["frames"]
    assert len(two_frames) == 1 and two_frames[0]["alternatives"] == joint["frames"][0]["alternatives"]
    seed_replayed = infer_panel(payload | {"reads": [*payload["reads"], asdict(seed) | {"library": "measured"}]})
    assert seed_replayed["local"]["status"] == "bounded_complete"
    assert seed_replayed["genome_copy"]["status"] == "calibration_seed_unresolved"
    assert seed_replayed["genome_copy"]["minimum_genomes"] is None
    qualified = payload | {"quality": {}}
    qualities = {"q1": "D" * LENGTH, "q2": "D" * LENGTH}
    qualified["seeds"] = [row | qualities for row in payload["seeds"]]
    qualified["reads"] = [row | qualities for row in payload["reads"]]
    normal = infer_panel(qualified)
    assert normal["quality"]["status"] == "bounded_complete" and normal["genome_copy"] == joint
    return {"minimum": joint["minimum_genomes"], "hypotheses": len(joint["frames"][0]["alternatives"]),
            "modes": ["literal", "quality"], "two_compressed_windows": True,
            "seed_counting_conflict": seed_replayed["genome_copy"]["status"]}


def flow_exclusion(number):
    seeds, reads, rule, _, raw = fixture(number, "two", four=True)
    rule, design = rule_ab(4, rule, exposure=160)
    pool = [row for row in reads if row.library != "measured"]
    channels = [(96, 240, 640, None)] + [
        (s - 80, s + 64, count, (s, allele)) for s, (allele, count) in product(SITES, (("A", 160), ("G", 480)))
    ]
    for j, (a, b, count, alt) in enumerate(channels):
        base = paired(raw, "", a, b, alt)
        pool.extend(PoolRead(replace(base, pair_id=f"flow_{j}_{i:06}"), "measured") for i in range(count))
    local = infer_multi_seed(seeds, pool, GROWTH, joint_occurrences=True)
    flow = fit_sampled_flow(local, rule, design, audit_single=True)
    assert flow.minimum_genomes == 2
    assert ((("A", "A"), 1), (("G", "G"), 3)) in genome_set(flow.frames[0])
    checks = flow.frames[0].single_genome_checks
    assert len(checks) == 25 and {check.status for check in checks} == {"count_interval"}
    assert all(check.observed[1] < check.required[0] or check.required[1] < check.observed[0] for check in checks)
    mixed = next(check for check in checks if check.copies == ((1, 1), (1, 1)))
    return {"minimum": flow.minimum_genomes, "checked_single_genomes": len(checks), "balanced_example": asdict(mixed)}


def scale(number, n):
    seeds, reads, rule, _, raw = fixture(number, "mixed", four=True)
    pool = [row for row in reads if row.library != "measured"]
    rows = [(304, 312, n, None)] + [(s - 80, s + 64, n // 2, (s, allele)) for s, allele in product(SITES, "AG")]
    for j, (a, b, count, alt) in enumerate(rows):
        base = paired(raw, "", a, b, alt)
        pool.extend(PoolRead(replace(base, pair_id=f"depth_{j}_{i:06}"), "measured") for i in range(count))
    design = SamplingDesign(n / 4, (2, 2), (1, 1), {region.name: (1, 1) for region in rule.regions})
    local = infer_multi_seed(seeds, pool, GROWTH, joint_occurrences=True)
    assert local.status == "bounded_complete" and sum(map(len, local.owners.values())) == len(pool)
    started = perf_counter()
    flow = fit_sampled_flow(local, rule, design, audit_single=True)
    elapsed = perf_counter() - started
    assert flow.minimum_genomes == 1 and len(flow.frames) == 1
    frame = flow.frames[0]
    group = next(group for group in frame.groups if group.members[0] == "depth_0_000000")
    assert len(group.members) == n and {o.starts for o in group.options} == {(304, 312), (784, 792)}
    assert len({o.cell for o in group.options}) == 2
    model = next(alt for alt in frame.alternatives if len(alt.genomes) == 1)
    key = group.members[0]
    before = perf_counter()
    assert check_sampled_allocation(frame, model, {(key, (304, 312)): n // 2, (key, (784, 792)): n // 2}) == "feasible"
    assert check_sampled_allocation(frame, model, {(key, (304, 312)): n // 2, (key, (784, 792)): n // 2 + 1}) == "infeasible"
    return {"ambiguous_measured": n, "physical": len(pool), "search_operations": local.search_operations,
            "coordinate_operations": local.coordinate_operations, "overlap_checks": local.overlap_checks,
            "genome_operations": flow.operations, "groups": len(frame.groups), "hypotheses": len(frame.alternatives),
            "index_seconds": local.index_seconds, "recognition_seconds": local.recognition_seconds,
            "join_seconds": local.solve_seconds, "fit_seconds": elapsed, "query_seconds": perf_counter() - before}


def run(pilot):
    seeds = (PILOT,) if pilot else tuple(HOLDOUT)
    small = {n: {kind: raw_case(n, kind) for kind in ("one", "two", "equivalent")} for n in seeds}
    depth = [scale(seeds[0], size) for size in (DEPTHS[:1] if pilot else DEPTHS)]
    invariants = ("search_operations", "coordinate_operations", "overlap_checks", "groups")
    assert len({tuple(row[k] for k in invariants) for row in depth}) == 1
    return {"read_length": LENGTH, "small": small, "single_seed": single_seed(seeds[-1]),
            "flow_exclusion": flow_exclusion(seeds[-1]), "depth": depth}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    print(json.dumps(run(parser.parse_args().pilot), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
