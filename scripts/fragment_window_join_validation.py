"""Validate joint placement, phase and allocation across two ordinary paired seeds."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import replace
from itertools import chain, combinations, product
import json
from random import Random
from time import perf_counter

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_allocation import check_counts
from scripts.fragment_engine_validation import proof_audit
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_window_join import join_windows


SEEDS = (12201, 12202, 12203, 12204, 12205, 12206)
DEPTHS = (2_000, 20_000, 200_000)
COPIES = (2, 3, 4)
SITES = (124, 244)
CONFIG = GrowthConfig(minimum_insert=42, maximum_insert=160, allowed_inserts=(42, 56, 76, 160),
                      minimum_start=-680, maximum_start=680, maximum_hops=40, budget=3_000_000)


def panel(number, copies=2):
    rng = Random(number)
    raw = rng.choices("ACGT", k=800)
    repeats = tuple(76 + 120 * i for i in range(copies))
    word = rng.choices("ACGT", k=44)
    for start in repeats:
        raw[start:start + len(word)] = word
    for site in SITES:
        raw[site] = "A"

    def pair(name, left, right, allele=None):
        sequence = raw.copy()
        if allele is not None:
            sequence[allele] = "G"
        return PairObservation(name, "".join(sequence[left:left + 40]),
                               reverse_complement("".join(sequence[right:right + 40])))

    last = repeats[-1] + 116
    translation = last + 18
    seeds = pair("left", 0, 680), pair("right", translation, 740)
    backbone = tuple(pair(f"path_{a}", a, a + 36) for a in range(0, last + 1, 24))
    rare = tuple(pair(f"rare_{site}", site - 20, site + 16, site) for site in SITES)
    ambiguous = tuple(pair(f"repeat_{i}", repeats[0] + i, repeats[0] + i + 2) for i in (0, 1))
    link = pair("link", SITES[0] - 20, SITES[1] - 20)
    gap = PairObservation("gap", rare[0].r1, "".join(rng.choices("ACGT", k=40)))
    core = (*ambiguous, gap)
    views = ((pair("lead", 0, 16), *backbone[:-1], rare[0], *core),
             (*backbone[1:], rare[1], *core))
    return seeds, views, link, translation, repeats, "".join(raw)


def brute_joint(raw, views, translation):
    """Search literal placements in the fixture templates, then enumerate ungrouped owners."""
    templates = tuple(raw[:SITES[0]] + a + raw[SITES[0] + 1:SITES[1]] + b + raw[SITES[1] + 1:]
                      for a, b in product("AG", repeat=2))

    def search(template, word):
        return tuple(i for i in range(len(template) - 39) if template[i:i + 40] == word)

    contents = {row.pair_id: (row.r1, row.r2.translate(str.maketrans("ACGT", "TGCA"))[::-1])
                for rows in views for row in rows}
    allowed = {name: {(a, b) for template in templates for a, b in product(search(template, left), search(template, right))
                      if b + 40 - a in CONFIG.allowed_inserts} for name, (left, right) in contents.items()}
    first, second = ({row.pair_id for row in rows} for rows in views)
    unshifted = {name: allowed[name] for name in first}
    relative = {name: {(a - translation, b - translation) for a, b in allowed[name]} for name in second}
    shared = {name for name in first & second if allowed[name]}
    candidates = {a - x for name in shared for a, _ in unshifted[name] for x, _ in relative[name]}
    worlds = {}
    for offset in candidates:
        shifted = {name: {(a + offset, b + offset) for a, b in options} for name, options in relative.items()}
        choices = {name: (unshifted[name] & shifted[name] if name in shared
                          else unshifted.get(name, set()) | shifted.get(name, set()))
                   for name, options in allowed.items() if options}
        if any(not options for options in choices.values()):
            continue
        per_world = {}
        for assignment in product(*(sorted(options) for options in choices.values())):
            rows = tuple(sorted(zip(choices, assignment, strict=True)))
            compatible = []
            for name, (a, b) in rows:
                l, r = contents[name]
                compatible.append({template[SITES[0]] + template[SITES[1]] for template in templates
                                   if template[a:a + 40] == l and template[b:b + 40] == r})
            for n in range(1, len(templates) + 1):
                solutions = {paths for paths in combinations(("AA", "AG", "GA", "GG"), n)
                             if all(set(paths) & options for options in compatible)}
                if solutions:
                    per_world[rows] = solutions
                    break
        if per_world:
            worlds[offset] = per_world
    return (unshifted, relative), worlds


def audit(seeds, views, translation, raw, result):
    expected_domains, expected = brute_joint(raw, views, translation)
    assert result.status == "bounded_complete" and result.bridge is None
    for seed, local, domains in zip(seeds, result.local, expected_domains, strict=True):
        growth = local.inference.growth
        actual = {name: {p.starts for p in growth.molecules[head].local}
                  for head, reps in local.owners.items() for rep in reps for name in result.owners[rep]}
        assert actual == domains
        proof_audit(growth, seed, CONFIG)
    found = {}
    for frame in result.frames:
        assert frame.fit.sites == SITES
        choices = {name: tuple(p.starts for p in group.layouts) for group in frame.allocation.groups
                   if group.layouts for name in group.members}
        phases = {pair for pair in combinations(("AA", "AG", "GA", "GG"), frame.fit.minimum_paths)
                  if frame.fit.accepts_minimum(pair)}
        assignments = {tuple(sorted(zip(choices, rows, strict=True))) for rows in product(*choices.values())}
        found[frame.translation] = dict.fromkeys(assignments, phases)
        fixed = Counter(layouts[0][0] for layouts in choices.values() if len(layouts) == 1)
        variable = {starts[0] for layouts in choices.values() if len(layouts) > 1 for starts in layouts}
        expected_counts = {tuple(sorted(Counter(layout[0] for _, layout in rows).items()))
                           for rows in expected[frame.translation]}
        for counts in product(range(len(choices) - sum(fixed.values()) + 1), repeat=len(variable)):
            actual = fixed + Counter(dict(zip(sorted(variable), counts, strict=True)))
            decision = check_counts(frame.allocation, actual)
            assert (decision.status == "feasible") == (tuple(sorted(actual.items())) in expected_counts)
    assert found == expected
    return set().union(*(solutions for worlds in found.values() for solutions in worlds.values()))


def small(number, controls=False):
    seeds, original, link, translation, repeats, raw = panel(number)
    replica = replace(next(row for row in original[0] if row.pair_id == "repeat_0"), pair_id="repeat_0_copy")
    views = tuple((*rows, replica) for rows in original)

    def run(rows, **limits):
        return join_windows([(seed, view, CONFIG) for seed, view in zip(seeds, rows, strict=True)], **limits)

    before = run(views)
    with_link = tuple((*rows, link) for rows in views)
    after = run(with_link)
    assert audit(seeds, views, translation, raw, before) == {("AA", "GG"), ("AG", "GA")}
    assert audit(seeds, with_link, translation, raw, after) == {("AA", "GG")}
    assert before.frames[0].allocation.groups == tuple(group for group in after.frames[0].allocation.groups
                                                       if group.members != ("link",))
    assert before.owners["repeat_0"] == ("repeat_0", "repeat_0_copy")
    assert before.visibility["repeat_0"] == ("left", "right") and before.owners["gap"] == ("gap",)
    for result in (before, after):
        assert sum(len(group.members) for group in result.frames[0].allocation.groups) == sum(map(len, result.owners.values()))
        assert result.visibility["rare_124"] == ("left",) and result.visibility["rare_244"] == ("right",)
        assert all(local.inference.growth.partial["gap"] for local in result.local)
        assert not result.local[0].inference.growth.molecules["gap"].local
        assert all(min(proof.depth for proof in proofs) > 1 for local in result.local
                   for layout, proofs in local.inference.growth.proofs.items() if layout.molecule.startswith("repeat"))

    details = {}
    if controls:
        replay = join_windows([(seed, (*reversed(rows), rows[0]), CONFIG)
                               for seed, rows in reversed(tuple(zip(seeds, views, strict=True)))])
        assert replay.frames == before.frames and replay.owners == before.owners
        assert replay.visibility == before.visibility
        apart = run((views[0], tuple(replace(row, pair_id="independent_" + row.pair_id) for row in views[1])))
        assert apart.status == "frame_unresolved" and len(apart.local) == 2 and not apart.frames
        conflict = replace(replica, q1="I" * 40)
        try:
            run((views[0], (*views[1], conflict)))
        except ValueError as error:
            assert "conflicting read content" in str(error)
        else:
            raise AssertionError("one physical ID carried different content")
        for resource in (run(views, closure_budget=1), run(views, join_budget=1), run(views, boundary_budget=1),
                         join_windows([(seeds[0], views[0], replace(CONFIG, budget=1)), (seeds[1], views[1], CONFIG)])):
            assert resource.status == "resource_unresolved" and not resource.frames
        restricted = join_windows([(replace(seeds[0], r2=replica.r2), views[0], CONFIG), (seeds[1], views[1], CONFIG)])
        assert restricted.status == "conditional_scope_unresolved" and not restricted.frames
        # A seed entirely in the repeated segment cannot distinguish the two frames.
        repeat_seed = replace(seeds[1], r1=raw[repeats[0] + 2:repeats[0] + 42])
        shared = next(row for row in views[0] if row.pair_id == "repeat_0")
        uncertain = join_windows([(seeds[0], views[0], CONFIG), (repeat_seed, (shared,), CONFIG)])
        assert uncertain.status == "bounded_complete"
        assert tuple(frame.translation for frame in uncertain.frames) == tuple(start + 2 for start in repeats)
        for frame in uncertain.frames:
            group = next(group for group in frame.allocation.groups if group.members == ("repeat_0",))
            assert tuple(p.starts for p in group.layouts) == ((frame.translation - 2, frame.translation),)
        details = {"replay_and_order": True, "nonshared_equal_sequence": apart.status,
                   "conflicting_identity_rejected": True, "distinct_seed_mate_frame": restricted.status,
                   "ambiguous_translations": tuple(frame.translation for frame in uncertain.frames),
                   "resource_cases": 4}
    return {"translation": translation, "phase_combinations": (2, 1), "replica_count": 2,
            "gap_remains_partial": True, "physical_input_enumeration": True, **details}


def scale(number, count, copies=2, linked=False):
    seeds, views, link, translation, repeats, _ = panel(number, copies)
    representatives = tuple(row for row in views[0] if row.pair_id.startswith("repeat_"))
    fixed = tuple(tuple(row for row in rows if not row.pair_id.startswith("repeat_")) + ((link,) if linked else ())
                  for rows in views)
    dense = count - len({row.pair_id for rows in fixed for row in rows})

    def depth():
        return (replace(representatives[i % 2], pair_id=f"molecule_{i:06}") for i in range(dense))

    result = join_windows([(seed, chain(rows, depth()), CONFIG) for seed, rows in zip(seeds, fixed, strict=True)])
    assert result.status == "bounded_complete" and len(result.frames) == 1
    frame = result.frames[0]
    assert frame.translation == translation and frame.fit.ordered_histories == (2 if linked else 4)
    assert frame.fit.accepts_minimum(("AA", "GG")) and frame.fit.accepts_minimum(("AG", "GA")) != linked
    assert sum(map(len, result.owners.values())) == count
    assert all(result.owners[f"rare_{site}"] == (f"rare_{site}",) for site in SITES)
    target, impossible = Counter(), Counter()
    layouts = 0
    for group in frame.allocation.groups:
        head = group.members[0]
        if head.startswith("molecule_"):
            lane = int(head[-1])
            assert group.members == tuple(f"molecule_{i:06}" for i in range(lane, dense, 2))
            assert result.visibility[head] == ("left", "right")
            assert {p.starts for p in group.layouts} == {(start + lane, start + lane + 2) for start in repeats}
            layouts += len(group.layouts)
            for position, placement in enumerate(group.layouts):
                target[placement.starts[0]] += len(group.members) // copies + (position < len(group.members) % copies)
            impossible[repeats[0]] += len(group.members)
        elif group.layouts:
            assert len(group.layouts) == 1
            target[group.layouts[0].starts[0]] += len(group.members)
            impossible[group.layouts[0].starts[0]] += len(group.members)
    started = perf_counter()
    fit = check_counts(frame.allocation, target)
    rejects = check_counts(frame.allocation, impossible)
    elapsed = perf_counter() - started
    assert fit.status == "feasible" and rejects.status == "infeasible"
    return {"molecules": count, "ambiguous_molecules": dense, "shared_duplicate_registrations": dense,
            "rare_molecules": len(SITES), "repeated_sites": copies, "ambiguous_layouts": layouts, "linked": linked,
            "phase_combinations": frame.fit.ordered_histories // 2, "count_augmentations": fit.augmentations,
            "phase_transitions": frame.fit.transitions_checked, "join_operations": result.join_operations,
            "overlap_checks": sum(x.overlap_checks for x in result.local) + result.closure_checks,
            "recognition_operations": sum(x.inference.growth.operations for x in result.local) + result.closure_operations,
            "registration_seconds": result.registration_seconds, "recognition_seconds": result.recognition_seconds,
            "join_seconds": result.join_seconds, "count_seconds": elapsed}


def run(pilot):
    seeds = (12191,) if pilot else SEEDS
    small_results = {str(seed): small(seed, controls=seed == seeds[0]) for seed in seeds}
    depths = [scale(seeds[0], n, linked=linked) for linked in (False, True) for n in (DEPTHS[:1] if pilot else DEPTHS)]
    keys = ("overlap_checks", "recognition_operations", "join_operations", "phase_transitions", "count_augmentations")
    for linked in (False, True):
        assert len({tuple(row[k] for k in keys) for row in depths if row["linked"] == linked}) == 1
    structures = [scale(seeds[-1], 2_000, n) for n in (COPIES[:2] if pilot else COPIES)]
    return {"small": small_results, "depth": depths, "structure": structures}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), sort_keys=True, indent=2))
