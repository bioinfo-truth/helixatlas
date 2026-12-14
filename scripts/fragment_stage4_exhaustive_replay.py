"""Replay every distinct eligible phase without a quota on sites or windows."""
from collections import Counter, defaultdict
from hashlib import sha256
import json

from scripts.fragment_stage3_acceptance import read_json, write_json
from scripts.fragment_stage4_join import join
from scripts.fragment_stage4_validation import inputs, phase_cases, replay_result, solve_seeds


def phase_experiments(discovery):
    """Two seed pairs can use the same physical bridge at different loci."""
    phases = {}
    counts = Counter()
    for pair, sites, phase in phase_cases(discovery):
        key = pair, sites, tuple(sorted(phase["bridge_ids"]))
        if key in phases and phase != phases[key]:
            raise ValueError("Different source observations for the same replay key")
        phases[key] = phase
        counts[pair, sites] += 1
    return [(pair, sites, removed, phases[pair, sites, removed], counts[pair, sites])
            for pair, sites, removed in sorted(phases)]


def case_table(experiments):
    def fingerprint(phase):
        body = json.dumps(phase, sort_keys=True, separators=(",", ":")).encode()
        return sha256(body).hexdigest()

    return [dict(file=f"replay-{i}.json", seeds=list(pair), sites=list(sites), removed=list(removed),
                 phase_sha256=fingerprint(phase), selected=count)
            for i, (pair, sites, removed, phase, count) in enumerate(experiments)]


def join_phase_inputs(windows, pair, rows, config, rules, sites):
    a, b = pair
    checked = join(windows[a], windows[b], rows, overlap=config.overlap, **rules)
    return dict(frames=checked["frames"], allocations=[
        dict(phases=[p for p in allocation["phases"] if tuple(p["sites"]) in sites])
        for allocation in checked["allocations"]])


def replay_groups(folder, experiments, rows, config, rules):
    groups = defaultdict(lambda: defaultdict(list))
    sites_by_pair = defaultdict(set)
    for i, (pair, sites, removed, phase, count) in enumerate(experiments):
        groups[removed][pair].append((i, sites, phase, count))
        sites_by_pair[pair].add(sites)
    if not groups:
        return dict(experiments=0, reduced_pools=0, hidden_seed_solves=0, restored_seed_solves=0)

    seeds = {n for pair in sites_by_pair for n in pair}
    restored_windows = solve_seeds(seeds, rows, config)
    restored = {pair:join_phase_inputs(restored_windows, pair, rows, config, rules, sites)
                for pair, sites in sites_by_pair.items()}
    del restored_windows

    seen = 0
    for removed, pairs in groups.items():
        dropped = set(removed)
        if not dropped <= rows.keys():
            raise ValueError("A frozen physical bridge is absent from the raw pool")
        reduced = {n:r for n,r in rows.items() if n not in dropped}
        targets = {n for pair in pairs for n in pair}
        hidden_windows = solve_seeds(targets, reduced, config)
        seen += len(targets)
        for pair, cases in pairs.items():
            sites = {case[1] for case in cases}
            hidden = join_phase_inputs(hidden_windows, pair, reduced, config, rules, sites)
            for i, positions, phase, count in cases:
                result = replay_result(pair, positions, phase, count, hidden, restored[pair])
                write_json(folder/f"replay-{i}.json", result)
        del hidden_windows, reduced
    return dict(experiments=len(experiments), reduced_pools=len(groups), hidden_seed_solves=seen,
                restored_seed_solves=len(seeds))


def replay_block(folder):
    discovery = read_json(folder/"discovery.json")
    experiments = phase_experiments(discovery)
    if case_table(experiments) != read_json(folder/"phase-cases.json"):
        raise ValueError("Discovery disagrees with the sealed exhaustive case table")
    rules = {k:True for k in ("require_context_agreement", "require_linked_seed_context", "require_reciprocal_seed_placements") if discovery.get(k)}
    del discovery
    _, rows, config = inputs(folder/"freeze.json")
    work = replay_groups(folder, experiments, rows, config, rules)
    write_json(folder/"exhaustive-work.json", work)


def verify_cases(folder):
    experiments = phase_experiments(read_json(folder/"discovery.json"))
    expected = case_table(experiments)
    if expected != read_json(folder/"phase-cases.json"):
        raise ValueError("Exhaustive case list changed or omitted an eligible case")
    if {p.name for p in folder.glob("replay-*.json")} != {r["file"] for r in expected}:
        raise ValueError("Exhaustive replay file set is incomplete or unexpected")
    for row in expected:
        actual = read_json(folder/row["file"])
        if any(actual.get(k) != row[k] for k in ("seeds","sites","removed","selected")):
            raise ValueError(f"Different raw replay in {row['file']}")
    return len(expected)
