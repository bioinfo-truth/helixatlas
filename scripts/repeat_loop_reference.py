"""Exhaustively score the frozen PE150 fixture by scanning materialized paths.

This development reference has no dependency on the repeat-loop implementation,
the replay index, or historical path scoring.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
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


def _window(case: dict, directory: Path) -> tuple[dict, dict]:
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
        pairs, ordinals = _window(case, manifest.parent)
        all_scores, full, bounded, attempted = {}, [], [], []
        for name, candidate in registered.items():
            path = candidate["sequence"]
            scores = {
                fragment: _score(path, pair, case["fragments"][fragment])
                for fragment, pair in pairs.items()
            }
            all_scores[name] = scores
            valid = all(row["accepted"] for row in scores.values())
            in_budget = candidate["traversals"] <= case["max_traversals"]
            if valid:
                full.append(name)
            if in_budget:
                attempted.append(path)
                if valid:
                    bounded.append(name)
        cases[case["id"]] = {
            "scores": all_scores,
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
