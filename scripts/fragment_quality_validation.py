"""Hold-out PE150 substitution tests with physical and template provenance."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import replace
from itertools import product
import json
from random import Random

from pilot import reverse_complement
from scripts.fragment_calibrated_flow import _Work
from scripts.fragment_pe150_validation import GROWTH, fixture, paired
from scripts.fragment_quality_flow import _singleton_differences, infer_quality_flow
from scripts.fragment_read_pool import PoolRead
from scripts.fragment_sampled_flow import check_sampled_allocation
from scripts.fragment_sampled_validation import PROFILES, TRUTHS, candidates, draw_panel, panel, sampling


SEEDS = (12801, 12802, 12803, 12804)
DEPTHS = (40, 160)
MODES = {"light": (0.15, 2), "heavy": (0.35, 4)}
HIGH = chr(33 + 35)
LOW = chr(33 + 6)


def high(row):
    return replace(row, q1=HIGH * len(row.r1), q2=HIGH * len(row.r2))


def qualified(records):
    return tuple(replace(row, pair=high(row.pair)) for row in records)


def substitutions(rows, rng, mode):
    fraction, per_mate = MODES[mode]
    stats = Counter()
    modified = []
    for row in rows:
        pair = high(row.pair)
        if row.library != "measured" or pair.pair_id.endswith("_000000") or rng.random() >= fraction:
            modified.append(replace(row, pair=pair))
            continue
        sequence, quality = [], []
        for mate, raw in enumerate((pair.r1, pair.r2)):
            positions = set(rng.sample(range(150), per_mate))
            if mate == 0 and ("_left_" in pair.pair_id or "_right_" in pair.pair_id):
                positions.add(80)
            letters, phred = list(raw), [HIGH] * len(raw)
            for pos in sorted(positions):
                phred[pos] = LOW
                stats["low_quality_bases"] += 1
                if rng.random() < 10 ** (-6 / 10):
                    letters[pos] = rng.choice(tuple(base for base in "ACGT" if base != raw[pos]))
                    stats["substitutions"] += 1
                else:
                    stats["unchanged_low_quality_bases"] += 1
            sequence.append("".join(letters))
            quality.append("".join(phred))
        modified.append(replace(row, pair=replace(pair, r1=sequence[0], r2=sequence[1], q1=quality[0], q2=quality[1])))
        stats["affected_pairs"] += 1
    return tuple(modified), dict(stats)


def verify_catalogue(result):
    """Enumerate unmasked compatibility with every independently rooted pair."""
    assert len(result.local.frames) == len(result.frames) == 1
    trusted = tuple((layout.starts, result.records[group.members[0]].pair)
                    for group in result.local.frames[0].allocation.groups for layout in group.layouts)
    seen = set()
    comparisons = 0
    for group in result.frames[0].groups:
        memberships = []
        for physical in group.members:
            raw = result.records[physical].pair
            masks = tuple(tuple(i for i, char in enumerate(q) if ord(char) - 33 < 20) if q else tuple(range(150))
                          for q in (raw.q1, raw.q2))
            assert masks == group.masked
            seen.add(physical)
            memberships.append(raw)
        raw = memberships[0]
        visible = [set(range(150)) - set(mask) for mask in group.masked]
        eligible = all(any(set(range(start, start + 24)) <= used for start in range(127)) for used in visible)
        reference = set()
        if eligible:
            for starts, template in trusted:
                comparisons += 1
                if all(all(a[i] == b[i] for i in used) for a, b, used in zip(
                        (raw.r1, raw.r2), (template.r1, template.r2), visible, strict=True)):
                    reference.add((starts, template.pair_id))
        observed = {(starts, head) for starts, heads in group.witnesses for head in heads}
        assert observed == reference
        assert raw == result.records[group.members[0]].pair
    assert seen == set(result.deferred)
    return comparisons


def audit(number, depth, truth, mode, topology):
    seeds, local, rule, templates, _ = topology
    dose = TRUTHS["shared" if truth == "one" else "separate"]
    provisional = draw_panel(local, templates, tuple(depth * value for value in dose))
    rng = Random(f"{number}/{depth}/{truth}/{mode}")
    reads, noise = substitutions(provisional.reads.values(), rng, mode)
    true_profile = PROFILES["one" if truth == "one" else "separate"]
    design, _ = sampling(depth, "uniform")
    result = infer_quality_flow(tuple(map(high, seeds)), reads, GROWTH, rule=rule, design=design)
    assert result.status == "bounded_complete"
    assert result.local.frames[0].fit.sites == (496, 976) and result.local.frames[0].bridge is None
    assert all(result.records[row.pair.pair_id] == row for row in reads)
    assert len(result.records) == len(reads) and set(result.records) == set(provisional.reads)
    assert len(result.deferred) == noise["affected_pairs"]
    assert result.genome_copy.status == "bounded_complete"
    candidate = candidates(result.genome_copy)
    expected_found = true_profile in candidate
    assert expected_found and (truth == "one" or result.genome_copy.minimum_genomes in (1, 2))
    if truth == "one":
        assert result.genome_copy.minimum_genomes == 1
        assert PROFILES["equivalent"] in candidate
    comparisons = verify_catalogue(result)
    assert all(group.status == "catalogue_compatible" for frame in result.frames for group in frame.groups)
    flow_groups = result.genome_copy.frames[0].groups
    assert sum(len(group.members) for group in flow_groups) == len(reads)
    ambiguous = [group for group in flow_groups if any(a.starts == b.starts and a.cell != b.cell
                                                       for a, b in product(group.options, repeat=2))]
    assert ambiguous
    return noise | {"true_profile_retained": expected_found, "minimum_genomes": result.genome_copy.minimum_genomes,
                    "physical_molecules": len(reads), "same_layout_mixed_cells": len(ambiguous),
                    "literal_catalogue_comparisons": comparisons, "masked_verification_operations": result.verification_operations}


def replace_base(raw, pos, others="ACGT"):
    base = next(base for base in others if base != raw[pos])
    return raw[:pos] + base + raw[pos + 1:]


def evidence_controls(number):
    seeds, topology, rule, templates, raw = panel(number)
    seeds = tuple(map(high, seeds))
    sparse = qualified(draw_panel(topology, templates, (1, 1, 1, 1, 0)).reads.values())
    design = replace(sampling(1, "uniform")[0], unit_bounds=(2, 2))
    rare = next(item for item in sparse if item.pair.pair_id == "rare_976")
    result = infer_quality_flow(seeds, sparse, GROWTH, rule=rule, design=design)
    assert result.local.frames[0].fit.sites == (496, 976)
    assert {PROFILES["one"], PROFILES["equivalent"]} <= candidates(result.genome_copy)
    assert rare.pair.pair_id not in result.deferred

    # A high-quality discrepancy outside the witnessed catalogue must stay raw.
    source = templates["right_A"]
    original = high(source.pair)
    unmatched = replace(original, pair_id="uncatalogued", r1=replace_base(original.r1, 80, "CT"),
                        q1=LOW + original.q1[1:])
    retained = infer_quality_flow(seeds, (*sparse, replace(source, pair=unmatched)), GROWTH, rule=rule, design=design)
    assert retained.status == "bounded_complete" and retained.genome_copy.status == "genome_copy_unresolved"
    assert "uncatalogued" in retained.genome_copy.frames[0].unresolved_owners
    assert retained.records["uncatalogued"].pair == unmatched

    uncertain_root = (replace(seeds[0], q1=""), *seeds[1:])
    assert infer_quality_flow(uncertain_root, sparse, GROWTH, rule=rule, design=design).status == "seed_quality_unresolved"
    limited = infer_quality_flow(seeds, (*sparse, replace(source, pair=unmatched)), GROWTH, rule=rule, design=design,
                                 verification_budget=1)
    assert limited.status == "resource_unresolved" and limited.local.status == "bounded_complete"

    # Deliberately miscalibrated high-Q error. Record the result as an external boundary.
    high_error = high(paired(raw, "highQ_error", 416, 560, (496, "C")))
    stress = (*sparse, PoolRead(high_error, "measured"))
    direct = infer_quality_flow(seeds, stress, GROWTH, rule=rule, design=design, check_single_mismatch=False)
    outside = infer_quality_flow(seeds, stress, GROWTH, rule=rule, design=design)
    assert "highQ_error" not in outside.deferred
    assert direct.genome_copy.minimum_genomes == outside.literal_minimum == 2
    assert outside.status == "high_quality_sensitive" and outside.genome_copy.minimum_genomes is None
    assert any(check.pair_id == "highQ_error" and check.alternative.minimum_genomes == 1 for check in outside.substitution_checks)
    assert outside.records["highQ_error"].pair == high_error and direct.local.frames == outside.local.frames

    # High local coverage distinguished from total pool depth, with a matched rare branch.
    dense = qualified(draw_panel(topology, templates, (80, 80, 80, 80, 80)).reads.values())
    dense_design = sampling(40, "uniform")[0]
    dense_error = infer_quality_flow(seeds, (*dense, PoolRead(high_error, "measured")), GROWTH, rule=rule, design=dense_design)
    assert dense_error.status == "high_quality_sensitive"
    assert dense_error.genome_copy.status == "genome_copy_unresolved"
    check = next(trial for trial in dense_error.substitution_checks if trial.pair_id == "highQ_error")
    assert check.alternative.minimum_genomes == 1
    neighborhood = check.neighborhoods[0]
    assert neighborhood.site == 496 and neighborhood.allele == "C"
    support = dict((base, count) for base, count, _ in neighborhood.support)
    assert support["C"] == 1 and support["A"] >= 80 and support["G"] >= 80

    rare_pool = qualified(draw_panel(topology, templates, (80, 80, 80, 320, 0)).reads.values())
    alternate = high(paired(raw, "staggered_rare_G", 900, 1044, (976, "G")))
    corroborated = infer_quality_flow(seeds, (*rare_pool, PoolRead(alternate, "context")), GROWTH)
    assert corroborated.status == "bounded_complete" and corroborated.local.frames[0].fit.sites == (496, 976)
    counts, starts = Counter(), set()
    for group in corroborated.local.frames[0].allocation.groups:
        if len(group.layouts) != 1:
            continue
        a, b = group.layouts[0].starts
        pair = corroborated.records[group.members[0]].pair
        atoms = dict(enumerate(pair.r1, a)) | dict(enumerate(reverse_complement(pair.r2), b))
        if 976 in atoms:
            counts[atoms[976]] += len(group.members)
            if atoms[976] == "G":
                starts.add((a, b))
    assert counts["A"] >= 320 and counts["G"] == 2 and len(starts) == 2
    assert not any(key[0] in {"rare_976", "staggered_rare_G"} for key, _ in
                   _singleton_differences(corroborated.local.frames, corroborated.records, _Work(100_000)))

    # Both possible capture roles stay attached to one set of three owners.
    seed_rows, reads, mixed_rule, _, _ = fixture(number, "mixed")
    masked = []
    for row in qualified(reads):
        pair = row.pair
        if pair.pair_id.startswith("flow_repeat_"):
            pair = replace(pair, r2=replace_base(pair.r2, 70), q2=pair.q2[:70] + LOW + pair.q2[71:])
        masked.append(replace(row, pair=pair))
    mixed_design = replace(design, maximum_genomes=1, region_rates={region.name: (1, 1) for region in mixed_rule.regions})
    mixed = infer_quality_flow(tuple(map(high, seed_rows)), masked, GROWTH, rule=mixed_rule, design=mixed_design)
    assert mixed.genome_copy.status == "bounded_complete"
    frame = mixed.genome_copy.frames[0]
    groups = [group for group in frame.groups if group.members[0] == "flow_repeat_0"]
    assert len(groups) == 1 and len(groups[0].members) == 3 and len(groups[0].options) == 2
    splits = {n for model in frame.alternatives for n in range(5) if
              check_sampled_allocation(frame, model, {("flow_repeat_0", (304, 312)): n}) == "feasible"}
    assert splits == {0, 1, 2, 3}
    verify_catalogue(mixed)
    return {"singleton_rare_context_retained": True, "unknown_high_quality_discrepancy_deferred": True,
            "missing_seed_quality_unresolved": True, "budget_keeps_local": True,
            "mixed_counts_at_marker": sorted(splits),
            "high_coverage_error_neighborhood": {"support": neighborhood.support,
                                                  "alternate_minimum_genomes": check.alternative.minimum_genomes},
            "high_coverage_rare_branch": {"support": dict(counts), "distinct_rare_paired_starts": len(starts)},
            "high_quality_stress": {"local": outside.status, "genome_copy": outside.genome_copy.status,
                                    "minimum_genomes": outside.genome_copy.minimum_genomes,
                                    "literal_minimum": direct.genome_copy.minimum_genomes}}


def run(pilot):
    seeds = (12791,) if pilot else SEEDS
    rows = {}
    for seed in seeds:
        topology = panel(seed)
        rows[str(seed)] = {f"{d}.{truth}.{mode}": audit(seed, d, truth, mode, topology)
                           for d, truth, mode in product(DEPTHS[:1] if pilot else DEPTHS, ("one", "two"), MODES)}
    high_depth = [row for cases in rows.values() for key, row in cases.items() if key.startswith("160.two.")]
    retained = sum(row["minimum_genomes"] == 2 for row in high_depth)
    return {"read_length": 150, "measured_panels": rows, "controls": evidence_controls(seeds[0]),
            "high_depth_two_source_detected": retained, "high_depth_two_source_trials": len(high_depth),
            "primary_criteria_passed": not high_depth or retained >= 0.75 * len(high_depth)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), indent=2, sort_keys=True))
