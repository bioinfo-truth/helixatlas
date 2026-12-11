"""Enumerate paired-fragment explanations for a registered local repeat loop."""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from itertools import product
from math import prod
from pathlib import Path

from Bio.Seq import reverse_complement

from .errors import SphereFlowError, ValidationError
from .replay import BASES, _read_pairs, _replay_view, exact_segment_starts
from .schema import validate_k

MATE_LENGTH = 150
STRANDS = ("+", "-")


def _validate_loop(loop: dict, k: int) -> None:
    prefix, cycle, exits = loop["prefix"], loop["cycle"], loop["exits"]
    if len(prefix) < k or not cycle or not exits:
        raise ValidationError("the repeat loop needs an entry, a cycle and at least one exit")
    if any(not sequence or set(sequence) - set(BASES) for sequence in [prefix, cycle, *exits.values()]):
        raise ValidationError("loop sequences must be nonempty uppercase ACGT")
    entry = prefix[-k:]
    if prefix.find(entry) != len(prefix) - k or (entry + cycle).find(entry, 1) != len(cycle):
        raise ValidationError("the prefix must end at the entry and the cycle must first return at its end")
    if any((entry + exit_sequence).find(entry, 1) != -1 for exit_sequence in exits.values()):
        raise ValidationError("an exit cannot return to the loop entry")
    if len({sequence[0] for sequence in [cycle, *exits.values()]}) != 1 + len(exits):
        raise ValidationError("the loop and exits must take distinct shifts at the entry")
    first, last = loop["traversal_range"]
    if not (type(first) is type(last) is int and 0 <= first <= last):
        raise ValidationError("invalid registered traversal range")


def _validate_constraint(constraint: dict) -> None:
    if constraint["orientation"] not in ("FR", "any"):
        raise ValidationError("the library orientation must be FR or any")
    for bounds in (constraint["library_span_bp"], constraint["observed_span_bp"]):
        if bounds is not None:
            lower, upper = bounds
            if not (type(lower) is type(upper) is int and 0 < lower <= upper):
                raise ValidationError("span bounds must be positive inclusive integers")


def _read_views(pairs: dict, k: int, *, extend_shared: bool = True) -> tuple[dict, dict]:
    queries = {literal for pair in pairs.values() for read in pair
               for literal in (read.sequence, reverse_complement(read.sequence))}
    views = {
        "+": _replay_view(pairs, k, "", queries, extend_shared=extend_shared),
        "-": _replay_view(pairs, k, "12", queries, extend_shared=extend_shared),
    }
    sources = {}
    for strand, view in views.items():
        for index, read in enumerate(view["reads"]):
            occurrence = next(
                row for row in view["segments"][read["sequence"]]["placements"]
                if row["read_index"] == index
            )
            sources[read["fragment_id"], read["mate"], strand] = read["sequence"], {
                "strand": strand,
                **occurrence,
            }
    return views, sources


def _placements(sequence: str, k: int, sources: dict, pairs: dict) -> tuple[dict, int]:
    starts = defaultdict(list)
    for offset in range(len(sequence) - k + 1):
        starts[sequence[offset : offset + k]].append((0, offset))
    hits = {literal: exact_segment_starts(literal, starts, [sequence], k)
            for literal in {literal for literal, _ in sources.values()}}
    placements = {(fragment, mate): [] for fragment in pairs for mate in (1, 2)}
    for (fragment, mate, _), (literal, source) in sources.items():
        for _, offset in hits[literal]:
            placements[fragment, mate].append({
                **source,
                "path_interval": [offset, offset + MATE_LENGTH],
            })
    return placements, sum(len(starts.get(literal[:k], ())) for literal in hits)


def _placement_pair(left: dict, right: dict, constraint: dict, k: int) -> dict:
    start1, end1 = left["path_interval"]
    start2, end2 = right["path_interval"]
    strand1, strand2 = left["strand"], right["strand"]
    outer_start, outer_end = min(start1, start2), max(end1, end2)
    span = outer_end - outer_start
    direction = ("F" if strand1 == "+" else "R") + ("F" if strand2 == "+" else "R")
    reasons = []
    if constraint["orientation"] == "FR" and (direction != "FR" or start2 < start1):
        reasons.append("library_orientation")
    for key in ("library_span_bp", "observed_span_bp"):
        bounds = constraint[key]
        if bounds is not None and not bounds[0] <= span <= bounds[1]:
            reasons.append(key)
    return {
        "orientation": direction,
        "r2_minus_r1_start_steps": start2 - start1,
        "outer_path_interval": [outer_start, outer_end],
        "outer_path_steps": span - k,
        "implied_span_bp": span,
        "exclusions": reasons,
    }


def _fragment_explanation(fragment_id: str, placements: dict, constraint: dict, k: int) -> dict:
    first, second = (placements[fragment_id, mate] for mate in (1, 2))
    alternatives = [
        {"placement_indices": [i, j], **_placement_pair(left, right, constraint, k)}
        for (i, left), (j, right) in product(enumerate(first), enumerate(second))
    ]
    compatible = any(not row["exclusions"] for row in alternatives)
    missing = [f"mate_{mate}_no_exact_placement"
               for mate, locations in enumerate((first, second), 1) if not locations]
    return {
        "fragment_id": fragment_id,
        "constraint": constraint,
        "mate_placements": [first, second],
        "placement_pairs": alternatives,
        "compatible": compatible,
        "exclusions": [] if compatible else missing or ["no_compatible_placement_pair"],
    }


def _relation_to_seed(interval: list[int], seed_interval: list[int]) -> str:
    start, end = interval
    seed_start, seed_end = seed_interval
    if end <= seed_start or seed_end <= start:
        return "disjoint"
    if start < seed_start and end > seed_end:
        return "extends_both"
    if start < seed_start:
        return "extends_left"
    if end > seed_end:
        return "extends_right"
    return "within"


def _seed_component(assignment: dict, seed: str) -> tuple[list[int], set[str]]:
    """Sweep the selected intervals and return the overlap component containing the seed."""
    connected = set()
    start = end = 0
    for fragment, (left, right) in sorted(assignment.items(), key=lambda row: row[1]):
        if left >= end:
            if seed in connected:
                break
            connected.clear()
            start, end = left, right
        else:
            end = max(end, right)
        connected.add(fragment)
    return [start, end], connected


class WindowAssignmentLimit(SphereFlowError):
    """The complete seed-window receipt would exceed its assignment budget."""


def _query_window(fragments: list[dict], seed: str, *,
                  max_assignments: int | None = None) -> tuple[dict, set[str]]:
    accepted = {
        row["fragment_id"]: [pair for pair in row["placement_pairs"] if not pair["exclusions"]]
        for row in fragments
    }
    missing = [fragment for fragment, choices in accepted.items() if not choices]
    others = [fragment for fragment, choices in accepted.items() if fragment != seed and choices]
    if max_assignments is not None:
        count = len(accepted[seed]) * prod(len(accepted[fragment]) for fragment in others)
        if count > max_assignments:
            raise WindowAssignmentLimit(f"{count} window assignments exceed the remaining budget")
    windows, supporting = [], set()
    exclusions = ["seed_no_compatible_placement_pair"]
    if accepted[seed]:
        exclusions = ["no_connected_assignment"]
    for seed_pair in accepted[seed]:
        initial = seed_pair["outer_path_interval"]
        alternatives = []
        for choices in product(*(accepted[fragment] for fragment in others)):
            selected = dict(zip(others, choices, strict=True))
            intervals = {fragment: pair["outer_path_interval"] for fragment, pair in selected.items()}
            reachable, connected = _seed_component({seed: initial, **intervals}, seed)
            unlinked = [fragment for fragment in others if fragment not in connected]
            compatible = not missing and not unlinked
            if compatible:
                exclusions = []
            supporting.update(connected)
            alternatives.append({
                "fragment_placement_indices": {
                    fragment: pair["placement_indices"] for fragment, pair in selected.items()
                },
                "relations_to_seed": {
                    fragment: _relation_to_seed(interval, initial) for fragment, interval in intervals.items()
                },
                "reachable_path_interval": reachable,
                "unlinked_fragment_ids": unlinked,
                "compatible": compatible,
            })
        windows.append({
            "seed_placement_indices": seed_pair["placement_indices"],
            "initial_path_interval": initial,
            "alternatives": alternatives,
        })
    return {
        "seed_fragment_id": seed,
        "initial_windows": windows,
        "missing_pair_fragment_ids": missing,
        "exclusions": exclusions,
    }, supporting


def _transition_evidence(views: dict, transitions: set[str]) -> dict:
    observed, unobserved = {}, []
    for literal in sorted(transitions):
        occurrences = [
            {"strand": strand, **placement}
            for strand, view in views.items()
            for placement in view["segments"].get(literal, {}).get("placements", ())
        ]
        if occurrences:
            observed[literal] = occurrences
        else:
            unobserved.append(literal)
    return {"observed": observed, "legal_unobserved": unobserved}


def _analyze_case(case: dict, loop: dict, k: int, directory: Path) -> dict:
    constraints = case["fragments"]
    seed = case["seed_fragment_id"]
    if seed not in constraints:
        raise ValidationError("the seed fragment must be included in the query window")
    rows, ordinals = _read_pairs(directory / case["r1"], directory / case["r2"])
    absent = constraints.keys() - rows.keys()
    if absent:
        raise ValidationError(f"missing query fragments: {sorted(absent)}")
    pairs = {fragment: pair for fragment, pair in rows.items() if fragment in constraints}
    for fragment, pair in pairs.items():
        _validate_constraint(constraints[fragment])
        if any(len(read.sequence) != MATE_LENGTH or set(read.sequence) - set(BASES) for read in pair):
            raise ValidationError(f"{fragment!r} must have two exact ACGT 150 bp mates")
    first, last = loop["traversal_range"]
    cap = case["max_traversals"]
    if type(cap) is not int or cap < 0:
        raise ValidationError("max_traversals must be a nonnegative integer")

    views, sources = _read_views(pairs, k)
    raw_reads = [
        {key: read[key] for key in ("fragment_id", "mate", "read_id", "header", "sequence", "quality")}
        | {"oriented_states": [position["state"] for position in read["positions"]]}
        for read in views["+"]["reads"]
    ]
    prefix, cycle, exits = loop["prefix"], loop["cycle"], loop["exits"]
    entry_offset = len(prefix) - k
    explanations, compatible = [], []
    transitions = set()
    work = dict.fromkeys((
        "candidate_states", "prefix_hits_checked", "exact_mate_placements", "placement_pairs",
        "seed_windows", "window_assignments",
    ), 0)
    for traversals, exit_id in product(range(first, min(cap, last) + 1), sorted(exits)):
        sequence = prefix + cycle * traversals + exits[exit_id]
        exit_offset = entry_offset + traversals * len(cycle)
        placements, prefix_checks = _placements(sequence, k, sources, pairs)
        fragments = [_fragment_explanation(f, placements, constraints[f], k) for f in pairs]
        window, anchored = _query_window(fragments, seed)
        supporting = [fragment for fragment in pairs if fragment in anchored]
        excluded = [fragment for fragment in pairs if fragment not in anchored]
        candidate_compatible = not window["exclusions"]
        identity = {"traversals": traversals, "exit_id": exit_id}
        if candidate_compatible:
            compatible.append(identity)
        explanations.append({
            **identity,
            "sequence": sequence,
            "entry_offset": entry_offset,
            "exit_offset": exit_offset,
            "path_steps": len(sequence) - k,
            "fragments": fragments,
            "window": window,
            "supporting_fragment_ids": supporting,
            "fragment_support_count": len(supporting),
            "excluded_fragment_ids": excluded,
            "compatible": candidate_compatible,
        })
        work["candidate_states"] += len(sequence) - k + 1
        work["prefix_hits_checked"] += prefix_checks
        work["exact_mate_placements"] += sum(len(rows) for rows in placements.values())
        work["placement_pairs"] += sum(len(row["placement_pairs"]) for row in fragments)
        work["seed_windows"] += len(window["initial_windows"])
        work["window_assignments"] += sum(len(row["alternatives"]) for row in window["initial_windows"])
        transitions.update(sequence[i : i + k + 1] for i in range(len(sequence) - k))

    registered_count = (last - first + 1) * len(exits)
    omitted = registered_count - len(explanations)
    if len(compatible) > 1:
        structural_status = "unresolved"
    elif omitted:
        structural_status = "undetermined"
    else:
        structural_status = "resolved" if compatible else "conflict"
    return {
        "id": case["id"],
        "inputs": {mate: case[mate] for mate in ("r1", "r2")},
        "window": {
            "seed_fragment_id": seed,
            "entry_kmer": prefix[-k:],
            "fragment_ids": list(pairs),
        },
        "fragments": [{"fragment_id": f, "input_ordinals": ordinals[f]} for f in pairs],
        "raw_reads": raw_reads,
        "explanations": explanations,
        "equivalence_classes": [compatible] if compatible else [],
        "structural_status": structural_status,
        "resource_status": "unresolved" if omitted else "complete",
        "enumeration": {
            "registered_traversal_range": [first, last],
            "max_traversals": cap,
            "registered_candidates": registered_count,
            "enumerated_candidates": len(explanations),
            "omitted_candidates": omitted,
        },
        "transitions": _transition_evidence(views, transitions),
        "work": {
            **work,
            "read_pairs_in_fastq": sum(map(len, ordinals.values())),
            "window_input_records": sum(len(ordinals[f]) for f in pairs),
            "window_unique_fragments": len(pairs),
            "window_raw_state_visits": sum(len(read["oriented_states"]) for read in raw_reads),
        },
    }


def analyze(manifest: Path) -> dict:
    config = json.loads(manifest.read_text())
    k = config["k"]
    validate_k(k)
    loop = config["loop"]
    _validate_loop(loop, k)
    cases = config["cases"]
    if not cases or len({case["id"] for case in cases}) != len(cases):
        raise ValidationError("case IDs must be nonempty as a collection and unique")
    return {
        "schema": "helixatlas.repeat-loop/1.1",
        "k": k,
        "mate_length": MATE_LENGTH,
        "scope": "registered_local_repeat_loop",
        "loop": loop,
        "cases": [_analyze_case(case, loop, k, manifest.parent) for case in cases],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    try:
        output = analyze(args.manifest)
    except (SphereFlowError, ValueError, OSError, EOFError, KeyError, TypeError) as error:
        parser.error(str(error))
    json.dump(output, sys.stdout, separators=(",", ":"))
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
