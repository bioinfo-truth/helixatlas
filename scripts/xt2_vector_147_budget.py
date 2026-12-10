"""Recompute the #147 certificate budget from public anonymous observations."""

import argparse
from collections import defaultdict
from dataclasses import replace
from io import BytesIO
from itertools import combinations, product
import json
from math import comb
from pathlib import Path
import subprocess
import tarfile
from tempfile import TemporaryDirectory

from helixatlas_path.xt2_m1_prototype import (
    LocalSegmentBackend, PrototypeConfig, SegmentGraph, verify_placements,
)
from scripts.xt2_sample_contract import digest
from scripts.xt2_vector_147_inventory import ARCHIVE, ARCHIVE_SHA256, CASE_NAMES, public_case


TARGET_UNITS = 128
INVENTORY = Path("benchmarks/xt2-vector-147/inventory.json")


def placement_groups(fragments):
    """Group by the exact oriented sequences used by the frozen verifier."""
    grouped = defaultdict(list)
    for fragment in fragments:
        grouped[fragment.oriented()].append(fragment)
    return [sorted(grouped[pair], key=lambda row: row.fragment_id) for pair in sorted(grouped)]


def literal_domain(path, first, second, config):
    """Independent paired scan used on paths reconstructed at k=25."""
    insert_min = config.insert_center - config.insertion_tolerance
    insert_max = config.insert_center + config.insertion_tolerance
    left = [i for i in range(len(path) - len(first) + 1) if path.startswith(first, i)]
    right = [i for i in range(len(path) - len(second) + 1) if path.startswith(second, i)]
    return [(a, b, b - a + len(second)) for a, b in product(left, right)
            if a <= b and insert_min <= b - a + len(second) <= insert_max]


def intervals(graph, path):
    offset = 0
    for part in graph.paths[path]:
        segment = graph.segments[part]
        yield part, offset, offset + segment.length
        offset += segment.length - (graph.k - 1)


def short_series(graph, config, fragments, groups, domains, minimum, first_seed):
    """Check the frozen seed and enumerate direct links between adjacent arms."""
    seed_id = first_seed["fragment"]
    seed = next(row for row in fragments if row.fragment_id == seed_id)
    backend = LocalSegmentBackend()
    local = backend.local_segments(graph, seed, config)
    candidates = backend.candidates(graph, seed, config, local)
    if candidates != graph.paths or any(
        backend.window(graph, seed, config, local, path) != (0, len(sequence))
        for path, sequence in graph.path_sequences.items()
    ):
        raise ValueError("frozen seed does not cover the complete finite graph")

    other_graph = SegmentGraph.build(fragments, replace(config, k=25))
    if sorted(other_graph.path_sequences.values()) != sorted(graph.path_sequences.values()):
        raise ValueError("k=25 and k=31 disagree on candidate sequences")
    k25_by_sha = {digest(seq.encode()): seq for seq in other_graph.path_sequences.values()}
    k25_paths = {name: k25_by_sha[digest(seq.encode())] for name, seq in graph.path_sequences.items()}
    seed_domain = next(domain for group, domain in zip(groups, domains, strict=True) if seed in group)
    if json.loads(json.dumps(seed_domain)) != first_seed["placements"]:
        raise ValueError("frozen seed placements changed")
    for group, domain in zip(groups, domains, strict=True):
        first, second = group[0].oriented()
        for path, sequence in k25_paths.items():
            if literal_domain(sequence, first, second, config) != domain.get(path, []):
                raise ValueError(f"literal domain differs for {group[0].fragment_id} on {path}")

    (observed,) = minimum
    arm_columns = [tuple(sorted(set(parts))) for parts in zip(*graph.paths.values(), strict=True)
                   if len(set(parts)) > 1]
    crosses = []
    windows = {path: {part: (lo, hi) for part, lo, hi in intervals(graph, path)} for path in graph.paths}
    eligible = sorted(zip(groups, domains, strict=True), key=lambda row: row[0][0].fragment_id)
    for left, right in zip(arm_columns, arm_columns[1:]):
        for path in observed:
            parts = graph.paths[path]
            left_arm, = set(parts).intersection(left)
            right_arm, = set(parts).intersection(right)
            key = (left_arm, right_arm)
            # A partial domain can witness a link if every one of its paths
            # agrees on the two arms. A third, unobserved arm remains free.
            agrees = {candidate for candidate, parts in graph.paths.items() if set(key).issubset(parts)}
            unique_words = []
            for arm, column in zip(key, (left, right), strict=True):
                sequence = graph.segments[arm].sequence
                alternative, = set(column) - {arm}
                opposite = graph.segments[alternative].sequence
                unique_words.append({sequence[i:i + graph.k] for i in range(len(sequence) - graph.k + 1)
                                     if sequence[i:i + graph.k] not in opposite})
            by_start = {}
            for group, domain in eligible:
                if seed in group or not set(domain) <= agrees:
                    continue
                starts = set()
                all_certified = True
                for candidate, placements in domain.items():
                    sequence = graph.path_sequences[candidate]
                    for placement in placements:
                        starts.add(placement[:2])
                        mates = zip(placement[:2], key, unique_words, strict=True)
                        all_certified &= all(any(sequence[i:i + graph.k] in words for i in range(
                            max(start, windows[candidate][arm][0]),
                            min(start + config.read_length, windows[candidate][arm][1]) - graph.k + 1,
                        )) for start, arm, words in mates)
                if len(starts) == 1 and all_certified:
                    (start,) = starts
                    by_start.setdefault(start, {
                        "molecule": group[0].fragment_id, "placement_domain": domain,
                    })
            crosses.append({"arms": key, "paths_with_link": sorted(agrees),
                            "available_distinct_starts": len(by_start),
                            "first_two_examples": list(by_start.values())[:2]})
    if any(link["available_distinct_starts"] < 2 for link in crosses):
        raise ValueError("observed cover lacks two independent starts for an adjacent link")

    seed_paths = list(seed_domain)
    varied, = [i for i, (a, b) in enumerate(zip(*(graph.paths[p] for p in seed_paths), strict=True))
               if a != b]
    left, right = (list(graph.paths[path]) for path in observed)
    left[varied], right[varied] = right[varied], left[varied]
    name_by_parts = {parts: path for path, parts in graph.paths.items()}
    swapped = tuple(sorted(name_by_parts[tuple(parts)] for parts in (left, right)))

    def predicate(paths):
        failures = [group[0].fragment_id for group, domain in zip(groups, domains, strict=True)
                    if not set(paths).intersection(domain)]
        return {
            "paths": paths, "all_groups_covered": not failures, "uncovered_groups": len(failures),
            "example_rejecting_molecule": min(failures, default=None),
            "seed_paths_in_combination": sorted(set(paths).intersection(seed_domain)),
        }

    return {"seed": seed_id, "seed_anchors": graph.anchors[seed_id], "seed_window": sorted(local),
            "seed_exact_domain": seed_domain, "segments": windows, "cross_arm_evidence": crosses,
            "k25_independent_literal_scan_agrees": True,
            "comparison": {"A": predicate(observed), "B": predicate(swapped)}}


def case_account(archive, name, directory, frozen, placement_output):
    config = PrototypeConfig()
    inputs = public_case(archive, name, directory, config)
    graph = SegmentGraph.build(inputs.fragments, config)
    if {path: info["sha256"] for path, info in inputs.files["files"].items()} != frozen["inputs"]:
        raise ValueError(f"frozen FASTQ check failed for {name}")
    groups = placement_groups(inputs.fragments)
    paths = sorted(graph.paths)
    if paths != sorted(frozen["paths"]) or len(inputs.fragments) != frozen["fragments"]:
        raise ValueError(f"frozen inputs or candidates changed for {name}")
    domains = []
    for group in groups:
        domain = {}
        for path in paths:
            sequence = graph.path_sequences[path]
            placements = verify_placements(sequence, group[0], (0, len(sequence)), config)
            if placements:
                domain[path] = placements
        if not domain:
            raise ValueError(f"no finite placement for {group[0].fragment_id}")
        domains.append(domain)
        ids = [row.fragment_id for row in group]
        print(json.dumps([name, ids, domain], separators=(",", ":"), sort_keys=True), file=placement_output)

    signatures = {frozenset(domain) for domain in domains}
    feasible = [combo for size in range(1, len(paths) + 1) for combo in combinations(paths, size)
                if all(not signature.isdisjoint(combo) for signature in signatures)]
    minimum_size = len(feasible[0])
    minimum = [combo for combo in feasible if len(combo) == minimum_size]
    if [list(combo) for combo in minimum] != frozen["minimum_covers"]:
        raise ValueError(f"frozen minimum covers changed for {name}")

    # Give the budget an even more favorable hypothetical shortcut. Any pair
    # wholly inside a segment could supply a positive, but proving that pair
    # still costs work and does not independently close its complete domain.
    path_intervals = {path: list(intervals(graph, path)) for path in paths}
    same_segment = sum(any(
        lo <= a and b + config.read_length <= hi
        for path, placements in domain.items() for a, b, _ in placements
        for _, lo, hi in path_intervals[path]
    ) for domain in domains)
    result = {
        "case": name, "inputs": frozen["inputs"], "physical_molecules": len(inputs.fragments),
        "paths": {path: {"length": len(graph.path_sequences[path]),
                         "sequence_sha256": digest(graph.path_sequences[path].encode())} for path in paths},
        "paired_sequence_groups": len(groups),
        "duplicate_molecules_eligible_for_positive_check_reuse": len(inputs.fragments) - len(groups),
        "positive_cover_lower_bound": len(groups),
        "positive_cover_and_path_materialization_lower_bound": len(groups) + len(paths),
        "full_domain_path_checks_without_cross_path_reuse": len(groups) * len(paths),
        "groups_uncovered_even_if_all_units_bought_first_positive": max(0, len(groups) - TARGET_UNITS),
        "possible_same_segment_positive_groups": same_segment,
        "lower_bound_even_if_all_same_segment_positives_were_free": len(groups) - same_segment,
        "maximum_placements_per_group_path": max(len(rows) for domain in domains for rows in domain.values()),
        "nonempty_combinations": 2 ** len(paths) - 1,
        "combinations_through_first_feasible_layer": sum(comb(len(paths), size)
                                                        for size in range(1, minimum_size + 1)),
        "minimum_size": minimum_size, "minimum_covers": minimum,
        "all_feasible_combinations": feasible,
    }
    if name.startswith("short_series"):
        result["short_series"] = short_series(
            graph, config, inputs.fragments, groups, domains, minimum, frozen["first_seed"],
        )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--placements", required=True, type=Path, help="write the exact finite domains (JSONL)")
    args = parser.parse_args()
    frozen = {row["case"]: row for row in json.loads(INVENTORY.read_text())["issue_140"]}
    archive_bytes = subprocess.check_output(["git", "show", ARCHIVE])
    if digest(archive_bytes) != ARCHIVE_SHA256:
        raise ValueError("#140 public archive SHA-256 mismatch")
    with (tarfile.open(fileobj=BytesIO(archive_bytes), mode="r:gz") as archive,
          TemporaryDirectory() as temp, args.placements.open("x") as placements):
        cases = [case_account(archive, name, Path(temp) / name, frozen[name], placements) for name in CASE_NAMES]
    print(json.dumps({"target_units": TARGET_UNITS, "public_archive_sha256": ARCHIVE_SHA256,
                      "cases": cases}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
