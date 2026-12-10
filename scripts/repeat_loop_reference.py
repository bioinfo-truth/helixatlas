"""Exhaustively score the frozen PE150 fixture by scanning materialized paths.

This development reference has no dependency on the repeat-loop implementation,
the replay index, or historical path scoring.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _records(path: Path, mate: int) -> list[tuple[str, str, str]]:
    lines = path.read_text().splitlines()
    if len(lines) % 4:
        raise ValueError("incomplete reference FASTQ")
    reads = []
    for i in range(0, len(lines), 4):
        header, sequence, plus, quality = lines[i : i + 4]
        if not (header.startswith("@") and header.endswith(f"/{mate}") and plus == "+"
                and len(sequence) == len(quality) == 150 and set(sequence) <= set("ACGT")):
            raise ValueError("invalid frozen reference FASTQ")
        reads.append((header, sequence, quality))
    return reads


def _pairs_for_case(case: dict, directory: Path) -> tuple[dict, dict]:
    pairs, ordinals = {}, defaultdict(list)
    for ordinal, (first, second) in enumerate(zip(
        _records(directory / case["r1"], 1), _records(directory / case["r2"], 2), strict=True,
    )):
        fragment_id = first[0][1:-2]
        if fragment_id != second[0][1:-2]:
            raise ValueError("reference requires paired IDs")
        if fragment_id in case["fragments"]:
            if pairs.setdefault(fragment_id, (first, second)) != (first, second):
                raise ValueError("conflicting reference pair")
            ordinals[fragment_id].append(ordinal)
    if pairs.keys() != case["fragments"].keys():
        raise ValueError("incomplete reference window")
    return pairs, ordinals


def _intervals(path: str, read: str) -> list[tuple[str, int, int]]:
    locations = []
    for start in range(len(path) - len(read) + 1):
        end = start + len(read)
        segment = path[start:end]
        if segment == read:
            locations.append(("+", start, end))
        if segment[::-1].translate(COMPLEMENT) == read:
            locations.append(("-", start, end))
    return sorted(locations)


def _score(path: str, pair: tuple, contract: dict) -> dict:
    left, right = (_intervals(path, read[1]) for read in pair)
    accepted, rejected = [], []
    for i, (strand1, start1, end1) in enumerate(left):
        for j, (strand2, start2, end2) in enumerate(right):
            interval = path[min(start1, start2) : max(end1, end2)]
            reasons = []
            if contract["orientation"] == "FR":
                if (strand1, strand2) != ("+", "-") or start1 > start2:
                    reasons.append("library_orientation")
            for name in ("library_span_bp", "observed_span_bp"):
                allowed = contract[name]
                if allowed is not None and len(interval) not in range(allowed[0], allowed[1] + 1):
                    reasons.append(name)
            if reasons:
                rejected.append([i, j, len(interval), reasons])
            else:
                accepted.append([i, j, len(interval)])
    return {"mates": [left, right], "accepted": accepted, "rejected": rejected}


def _window_reference(seed: str, scores: dict) -> tuple[dict, list[str]]:
    # Derive intervals from the separately scanned mate coordinates.
    choices = {}
    for fragment, score in scores.items():
        first, second = score["mates"]
        choices[fragment] = {
            (i, j): (min(first[i][1], second[j][1]), max(first[i][2], second[j][2]))
            for i, j, _ in score["accepted"]
        }

    missing = [fragment for fragment in choices if not choices[fragment]]
    others = [fragment for fragment in choices if fragment != seed and choices[fragment]]
    windows, supported = [], set()
    for seed_indices, (start, end) in choices[seed].items():
        alternatives = []
        for indices in product(*(choices[fragment] for fragment in others)):
            positions = dict(zip(others, indices, strict=True))
            intervals = {fragment: choices[fragment][pair] for fragment, pair in positions.items()}
            intervals[seed] = (start, end)

            # Find the seed's component by graph traversal on pairwise interval intersections.
            reached = {seed}
            pending = [seed]
            while pending:
                left, right = intervals[pending.pop()]
                for fragment, (low, high) in intervals.items():
                    if fragment not in reached and max(left, low) < min(right, high):
                        reached.add(fragment)
                        pending.append(fragment)
            supported.update(reached)
            unlinked = [fragment for fragment in others if fragment not in reached]

            relations = {}
            for fragment in others:
                low, high = intervals[fragment]
                if max(start, low) >= min(end, high):
                    relations[fragment] = "disjoint"
                else:
                    relations[fragment] = {
                        (False, False): "within",
                        (True, False): "extends_left",
                        (False, True): "extends_right",
                        (True, True): "extends_both",
                    }[low < start, high > end]
            alternatives.append({
                "fragment_placement_indices": {
                    fragment: list(pair) for fragment, pair in positions.items()
                },
                "relations_to_seed": relations,
                "reachable_path_interval": [
                    min(intervals[fragment][0] for fragment in reached),
                    max(intervals[fragment][1] for fragment in reached),
                ],
                "unlinked_fragment_ids": unlinked,
                "compatible": not (missing or unlinked),
            })
        windows.append({
            "seed_placement_indices": list(seed_indices),
            "initial_path_interval": [start, end],
            "alternatives": alternatives,
        })
    exclusions = []
    if not windows:
        exclusions.append("seed_no_compatible_placement_pair")
    elif not any(alternative["compatible"] for window in windows for alternative in window["alternatives"]):
        exclusions.append("no_connected_assignment")
    return {
        "seed_fragment_id": seed,
        "initial_windows": windows,
        "missing_pair_fragment_ids": missing,
        "exclusions": exclusions,
    }, [fragment for fragment in choices if fragment in supported]


def _transitions(paths: list[str], pairs: dict, k: int) -> dict:
    legal = {path[i : i + k + 1] for path in paths for i in range(len(path) - k)}
    evidence = defaultdict(list)
    reads = [read for pair in pairs.values() for read in pair]
    for index, (_, read, _) in enumerate(reads):
        for start in range(len(read) - k):
            segment = read[start : start + k + 1]
            for strand, literal in (("+", segment), ("-", segment[::-1].translate(COMPLEMENT))):
                if literal in legal:
                    evidence[literal].append([index, strand, start])
    return {
        "observed": {literal: sorted(evidence[literal]) for literal in sorted(evidence)},
        "legal_unobserved": sorted(legal - evidence.keys()),
    }


def exhaust(manifest: Path, fasta: Path) -> dict:
    config = json.loads(manifest.read_text())
    k = config["k"]
    entry = config["loop"]["prefix"][-k:]
    registered = {}
    for record in fasta.read_text().strip().split(">")[1:]:
        header, *lines = record.splitlines()
        traversals, exit_id = header.split("/", 1)
        path = "".join(lines)
        junctions = [i for i in range(len(path) - k + 1) if path[i : i + k] == entry]
        if len(junctions) != int(traversals) + 1:
            raise ValueError("reference path disagrees with registered traversal count")
        registered[header] = {
            "traversals": int(traversals), "exit_id": exit_id, "sequence": path,
            "entry_offset": junctions[0], "exit_offset": junctions[-1],
        }

    cases = {}
    for case in config["cases"]:
        pairs, ordinals = _pairs_for_case(case, manifest.parent)
        seed = case["seed_fragment_id"]
        if seed not in pairs:
            raise ValueError("reference requires a registered seed fragment")
        all_scores, full, bounded, attempted = {}, [], [], []
        windows, supporting_ids = {}, {}
        for name, candidate in registered.items():
            path = candidate["sequence"]
            scores = {
                fragment: _score(path, pair, case["fragments"][fragment])
                for fragment, pair in pairs.items()
            }
            all_scores[name] = scores
            windows[name], supporting_ids[name] = _window_reference(seed, scores)
            valid = not windows[name]["exclusions"]
            in_budget = candidate["traversals"] <= case["max_traversals"]
            if valid:
                full.append(name)
            if in_budget:
                attempted.append(path)
                if valid:
                    bounded.append(name)
        cases[case["id"]] = {
            "scores": all_scores,
            "windows": windows,
            "supporting_fragment_ids": supporting_ids,
            "compatible_full": full,
            "compatible_within_budget": bounded,
            "input_ordinals": ordinals,
            "transitions": _transitions(attempted, pairs, k),
        }
    return {"paths": registered, "cases": cases}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("registered_fasta", type=Path)
    args = parser.parse_args()
    json.dump(exhaust(args.manifest, args.registered_fasta), sys.stdout, separators=(",", ":"))
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
