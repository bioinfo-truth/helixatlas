"""Compare registered fragment-local explanations, with optional cross-region shape."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

from .errors import SphereFlowError, ValidationError
from .repeat_loop import (
    MATE_LENGTH,
    WindowAssignmentLimit,
    _fragment_explanation,
    _placements,
    _query_window,
    _read_views,
    _validate_constraint,
    _validate_loop,
)
from .replay import BASES, _read_pairs
from .sampling_capacity import SamplingCapacity
from .schema import validate_k


def _candidate_id(paths: list[tuple[str, int]]) -> str:
    return sha256(json.dumps(sorted(paths), separators=(",", ":")).encode()).hexdigest()


def _catalog(case: dict, k: int, budget: int) -> tuple[int, list, list]:
    if "loop" in case:
        loop = case["loop"]
        _validate_loop(loop, k)
        low, high = loop["traversal_range"]
        count = (high - low + 1) * len(loop["exits"])
        if count > budget:
            return count, [], []
        return count, [
            ([(loop["prefix"] + loop["cycle"] * turns + exit_seq, 1)],
             {"turns": turns, "exit": name})
            for turns, (name, exit_seq) in product(range(low, high + 1), sorted(loop["exits"].items()))
        ], []
    forks = case["forks"]
    prefix, middle, suffix = (forks[key] for key in ("prefix", "middle", "suffix"))
    branches = [sorted(pair) for pair in forks["branches"]]
    left, right = branches
    if any(not seq or set(seq) - set(BASES) for seq in [prefix, middle, suffix, *left, *right]):
        raise ValidationError("fork sequences must be nonempty uppercase ACGT")
    if any(len(pair) != 2 or pair[0] == pair[1] or len(pair[0]) != len(pair[1]) for pair in branches):
        raise ValidationError("the two fork regions need distinct equal-length alternatives")
    left_end = len(prefix) + len(left[0])
    right_start = left_end + len(middle)
    regions = [(len(prefix), left_end), (right_start, right_start + len(right[0]))]
    copies = forks["marginal_copies"]
    if type(copies) is not int or copies < 1:
        raise ValidationError("marginal copy count must be a positive integer")
    if copies + 1 > budget:
        return copies + 1, [], regions
    phases = [prefix + a + middle + b + suffix for a, b in product(left, right)]
    return copies + 1, [
        ([(seq, n) for seq, n in zip(phases, [x, copies - x, copies - x, x], strict=True) if n],
         {"phase_copies": [[x, copies - x], [copies - x, x]]})
        for x in range(copies + 1)
    ], regions


def _assign_distinct(options: dict, work: Counter, work_key: str) -> dict:
    """Find an injection or return a Hall deficiency from the failed augmenting search."""
    owners = {}

    def augment(fragment: str) -> bool:
        reached.add(fragment)
        for slot in sorted(options[fragment]):
            work[work_key] += 1
            if slot in visited:
                continue
            visited.add(slot)
            if slot not in owners or augment(owners[slot]):
                owners[slot] = fragment
                return True
        return False

    for fragment in sorted(options):
        visited, reached = set(), set()
        if not augment(fragment):
            return {"deficiency": {"fragment_ids": sorted(reached), "slots": sorted(visited)}}
    return {"witness": {fragment: slot for slot, fragment in sorted(owners.items())}}


def _assign_slots(options: dict, work: Counter, work_key: str, capacity: SamplingCapacity) -> dict:
    if capacity == SamplingCapacity.ONE_PER_SLOT:
        return _assign_distinct(options, work, work_key)
    witness = {}
    for fragment, slots in sorted(options.items()):
        if not slots:
            return {"deficiency": {"fragment_ids": [fragment], "slots": []}}
        witness[fragment] = min(slots)
        work[work_key] += 1
    return {"witness": witness}


def _covers(interval: list[int], region: tuple[int, int]) -> bool:
    return interval[0] <= region[0] and region[1] <= interval[1]


def _shape(paths: list, fragments: list, pair_slots: dict, regions: list, work: Counter,
           capacity: SamplingCapacity) -> dict:
    options, support = {}, defaultdict(list)
    for row in fragments:
        fragment = row["fragment_id"]
        traces = set()
        has_local_placement = False
        for pair in row["placement_pairs"]:
            if pair["exclusions"]:
                continue
            left, right = (row["mate_placements"][i][index]
                           for i, index in enumerate(pair["placement_indices"]))
            work["shape_placement_checks"] += 1
            if not all(_covers(mate["path_interval"], region)
                       for mate, region in zip((left, right), regions, strict=True)):
                has_local_placement = True
                continue
            source = []
            for mate, (start, end) in zip((left, right), regions, strict=True):
                offset = mate["path_interval"][0]
                raw_start, raw_end = start - offset, end - offset
                if mate["strand"] == "-":
                    raw_start, raw_end = MATE_LENGTH - raw_end, MATE_LENGTH - raw_start
                source.append({"read_index": mate["read_index"], "original_interval": [raw_start, raw_end],
                               "path_interval": [start, end], "strand": mate["strand"]})
            path = pair["path_index"]
            starts = (left["path_interval"][0], right["path_interval"][0])
            ordered_alleles = tuple(paths[path][0][a:b] for a, b in regions)
            support[ordered_alleles].append({"fragment_id": fragment, "path_index": path,
                                            "starts": starts, "sources": source})
            traces.update(slot for slot in pair_slots[fragment] if slot[0] == path and slot[2:] == starts)
        # Optional local placements prevent using this molecule as a compulsory cross-region trace.
        if traces and not has_local_placement:
            options[fragment] = traces
    all_support = []
    for alleles, rows in sorted(support.items()):
        at_start = defaultdict(set)
        for row in rows:
            at_start[row["starts"]].add(row["fragment_id"])
        all_support.append({
            "ordered_alleles": alleles,
            "molecule_count": len({row["fragment_id"] for row in rows}),
            "distinct_start_count": len(at_start),
            "start_distribution": [{"starts": starts, "fragment_ids": sorted(fragments)}
                                   for starts, fragments in sorted(at_start.items())],
            "sources": rows,
        })
    return {"support": all_support,
            "slot_options": {f: sorted(slots) for f, slots in options.items()},
            **_assign_slots(options, work, "shape_slot_edges_examined", capacity)}


def _base(paths: list, obs: dict, sources: dict, pairs: dict, k: int,
          work: Counter, capacity: SamplingCapacity, max_assignments: int | None) -> tuple[dict, dict]:
    fragments = {f: {"fragment_id": f, "mate_placements": [[], []], "placement_pairs": []}
                 for f in sorted(pairs)}
    assay = "assay_starts" in obs
    slots_by_start = [{f: set() for f in fragments} for _ in range(2)]
    pair_slots = {f: set() for f in fragments}
    layout = {tuple(starts) for starts in obs.get("assay_starts", ())}
    for path_index, (sequence, copies) in enumerate(paths):
        placements, checks = _placements(sequence, k, sources, pairs)
        work["expanded_path_states"] += len(sequence) - k + 1
        work["mate_prefix_checks"] += checks
        work["exact_mate_placements"] += sum(map(len, placements.values()))
        for fragment, dest in fragments.items():
            constraint = obs["fragments"][fragment]
            row = _fragment_explanation(fragment, placements, constraint, k)
            work["pair_geometry_checks"] += len(row["placement_pairs"])
            first, second = row["mate_placements"]
            offsets = [len(mates) for mates in dest["mate_placements"]]
            for target, mates in zip(dest["mate_placements"], (first, second), strict=True):
                target.extend({"path_index": path_index, **m} for m in mates)
            if assay:
                starts_by_mate = [
                    {m["path_interval"][0] for m in mates if m["strand"] == strand}
                    for mates, strand in zip((first, second), ("+", "-"), strict=True)
                ]
                for a, b in sorted(layout):
                    # Slot geometry is public, including its opposing start, independent of allele.
                    outer_span = b - a + MATE_LENGTH
                    if any(bounds is not None and not bounds[0] <= outer_span <= bounds[1]
                           for bounds in (constraint["library_span_bp"], constraint["observed_span_bp"])):
                        continue
                    for index, start in enumerate((a, b)):
                        work["local_slot_checks"] += 1
                        if start in starts_by_mate[index]:
                            slots_by_start[index][fragment].update(
                                (path_index, copy, a, b) for copy in range(copies)
                            )
            for pair in row["placement_pairs"]:
                a, b = pair["placement_indices"]
                starts = (first[a]["path_interval"][0], second[b]["path_interval"][0])
                if assay and starts not in layout:
                    pair["exclusions"].append("unregistered_sampling_slot")
                if assay and not pair["exclusions"]:
                    pair_slots[fragment].update((path_index, copy, *starts) for copy in range(copies))
                dest["placement_pairs"].append({
                    **pair, "path_index": path_index,
                    "placement_indices": [a + offsets[0], b + offsets[1]],
                })

    # A coordinate-ambiguous mate would require joint assignment across seed windows.
    # This assay fixes at most one slot coordinate per mate, but allows every copy.
    if assay and any(len({slot[2:] for slot in slots}) > 1
                     for choices in slots_by_start for slots in choices.values()):
        raise ValidationError("the registered fork assay needs one local coordinate per observable mate")
    rows = list(fragments.values())
    window, _ = _query_window(rows, obs["seed_fragment_id"], max_assignments=max_assignments)
    work["seed_windows"] += len(window["initial_windows"])
    work["window_assignments"] += sum(len(row["alternatives"]) for row in window["initial_windows"])
    local_flow = [
        {"slot_options": {f: sorted(slots) for f, slots in choices.items()},
         **_assign_slots(choices, work, "local_slot_edges_examined", capacity)}
        for choices in slots_by_start
    ] if assay else []
    exclusions = window["exclusions"].copy()
    if any("deficiency" in flow for flow in local_flow):
        exclusions.append("local_mate_coverage_capacity")
    return {"fragments": rows, "window": window, "local_flow": local_flow,
            "exclusions": exclusions}, pair_slots


def _path_coverage(paths: list, base: dict, k: int) -> list[dict]:
    window = base["window"]
    seed = window["seed_fragment_id"]
    assignments = [(initial, alt) for initial in window["initial_windows"]
                   for alt in initial["alternatives"]]
    # Excluded candidates can still show partial evidence in the seed component.
    assignments = [row for row in assignments if row[1]["compatible"]] or assignments
    choices = defaultdict(set)
    for initial, alt in assignments:
        choices[seed].add(tuple(initial["seed_placement_indices"]))
        for fragment, indices in alt["fragment_placement_indices"].items():
            choices[fragment].add(None if fragment in alt["unlinked_fragment_ids"] else tuple(indices))

    sources = [[] for _ in paths]
    possible = [set() for _ in paths]
    localized = [set() for _ in paths]
    for fragment in base["fragments"]:
        fragment_id = fragment["fragment_id"]
        pairs = sorted(pair for pair in choices[fragment_id] if pair is not None)
        for mate, placements in enumerate(fragment["mate_placements"]):
            by_placement = defaultdict(list)
            for pair in pairs:
                by_placement[pair[mate]].append(pair)
            unique = len(by_placement) == 1 and None not in choices[fragment_id]
            for index, pair_indices in sorted(by_placement.items()):
                placement = placements[index]
                path_index = placement["path_index"]
                start, end = placement["path_interval"]
                edge_offsets = range(start, end - k)
                possible[path_index].update(edge_offsets)
                if unique:
                    localized[path_index].update(edge_offsets)
                sources[path_index].append({
                    "fragment_id": fragment_id, "mate_placement_index": index,
                    "pair_placement_indices": pair_indices, "uniquely_placed": unique,
                    **{key: placement[key] for key in
                       ("read_index", "strand", "original_interval", "path_interval")},
                })

    return [
        {"sequence": sequence, "copies": copies, "placement_coverage": sources[index],
         "unobserved_edge_offsets": sorted(set(range(len(sequence) - k)) - possible[index]),
         "ambiguously_covered_edge_offsets": sorted(possible[index] - localized[index])}
        for index, (sequence, copies) in enumerate(paths)
    ]


def _inputs(panel: Path, case_id: str) -> tuple[dict, int, int]:
    config = json.loads(panel.read_text())
    k, budget, cases = config["k"], config["max_candidates"], config["cases"]
    validate_k(k)
    if not (config["mate_length"] == MATE_LENGTH and type(budget) is int and 1 <= budget <= 64
            and 1 <= len(cases) <= 6 and len(set(cases)) == len(cases) and case_id in cases
            and Path(case_id).name == case_id):
        raise ValidationError("invalid registered panel or unknown case")
    obs = json.loads(panel.with_name(f"{case_id}.json").read_text())
    if obs["seed_fragment_id"] not in obs["fragments"]:
        raise ValidationError("the seed must be an input paired fragment")
    if ("loop" in obs) == ("forks" in obs) or ("forks" in obs) != ("assay_starts" in obs):
        raise ValidationError("choose one registered local topology and provide its assay design")
    for constraint in obs["fragments"].values():
        _validate_constraint(constraint)
        if "assay_starts" in obs and constraint["orientation"] != "FR":
            raise ValidationError("the registered fork assay requires FR")
    if "assay_starts" in obs:
        forks = obs["forks"]
        length = sum(len(forks[key]) for key in ("prefix", "middle", "suffix"))
        length += sum(len(branch[0]) for branch in forks["branches"])
        if not obs["assay_starts"] or any(
            not (type(a) is type(b) is int and 0 <= a <= b <= length - MATE_LENGTH)
            for a, b in obs["assay_starts"]
        ):
            raise ValidationError("invalid fork assay coordinates")
    return obs, k, budget


def predict(panel: Path, case_id: str, morphology: bool = False, *,
            sampling_capacity: SamplingCapacity | str | None = None,
            max_window_assignments: int | None = None) -> dict:
    if max_window_assignments is not None and (
        type(max_window_assignments) is not int or max_window_assignments < 0
    ):
        raise ValidationError("window assignment budget must be a nonnegative integer")
    capacity = SamplingCapacity.ONE_PER_SLOT if sampling_capacity is None else SamplingCapacity(sampling_capacity)
    obs, k, budget = _inputs(panel, case_id)
    count, catalog, regions = _catalog(obs, k, budget)
    report = {"case": case_id, "morphology": morphology, "candidate_budget": budget,
              "registered_candidates": count, "regions": regions}
    if sampling_capacity is not None:
        report["sampling_capacity"] = capacity.value
    work = Counter(dict.fromkeys((
        "candidates_expanded", "expanded_path_states", "mate_prefix_checks", "exact_mate_placements",
        "pair_geometry_checks", "window_assignments", "seed_windows", "local_slot_checks",
        "local_slot_edges_examined", "shape_placement_checks", "shape_slot_edges_examined",
        "raw_state_visits",
    ), 0))
    if regions:
        layout = obs["assay_starts"]
        if any(len({starts[mate] for starts in layout}) != len(layout) for mate in (0, 1)):
            raise ValidationError("fork assay starts must distinguish slots within each mate")
        for first, second in layout:
            reads = [(first, first + MATE_LENGTH), (second, second + MATE_LENGTH)]
            touches = [any(a < end and start < b for a, b in reads) for start, end in regions]
            if all(touches) and not all(_covers(mate, region)
                                        for mate, region in zip(reads, regions, strict=True)):
                raise ValidationError("a cross-region slot must observe both complete fork regions")
    if not catalog:
        return report | {"status": "resource_unresolved", "limit": "candidate_budget",
                         "retained": [], "candidates": [], "work": work}

    for key in ("r1", "r2"):
        if Path(obs[key]).name != obs[key]:
            raise ValidationError("FASTQ paths must be relative filenames within the anonymous panel")
    pairs, ordinals = _read_pairs(*(panel.with_name(obs[key]) for key in ("r1", "r2")))
    if pairs.keys() != obs["fragments"].keys():
        raise ValidationError("paired IDs must match the registered local observations")
    if any(len(read.sequence) != MATE_LENGTH or set(read.sequence) - set(BASES)
           for pair in pairs.values() for read in pair):
        raise ValidationError("local observations require exact ACGT PE150")
    pairs = dict(sorted(pairs.items()))
    # This receipt uses directed k+1 edges and explicitly queried whole mates.
    # Shared intermediate prefixes are only emitted by the general replay view.
    views, sources = _read_views(pairs, k, extend_shared=False)
    raw = [
        {key: row[key] for key in ("fragment_id", "mate", "read_id", "header", "sequence", "quality")}
        | {"states": [p["state"] for p in row["positions"]]}
        for row in views["+"]["reads"]
    ]
    work["raw_state_visits"] = sum(len(row["states"]) for row in raw)
    # This is directed literal flow across input reads. Candidate offsets are covered
    # separately by the read intervals of compatible local placements.
    flow = {}
    for strand, view in views.items():
        for literal, row in view["segments"].items():
            if len(literal) != k + 1:
                continue
            for hit in row["placements"]:
                source = raw[hit["read_index"]]
                constraint = obs["fragments"][source["fragment_id"]]
                if constraint["orientation"] == "FR" and strand != ("+" if source["mate"] == 1 else "-"):
                    continue
                flow.setdefault(literal, []).append([hit["read_index"], strand, hit["original_interval"]])
    candidates, retained = [], []
    limit = {}
    for index, (paths, structure) in enumerate(catalog):
        paths.sort()
        identity = _candidate_id(paths)
        work["candidates_expanded"] += 1
        remaining = None if max_window_assignments is None else max_window_assignments - work["window_assignments"]
        try:
            base, slots = _base(paths, obs, sources, pairs, k, work, capacity, remaining)
        except WindowAssignmentLimit:
            limit = {"limit": "window_assignment_budget",
                     "unassessed": sorted(_candidate_id(pending) for pending, _ in catalog[index:])}
            break
        shape = _shape(paths, base["fragments"], slots, regions, work, capacity) if (
            morphology and regions and not base["exclusions"]
        ) else None
        exclusions = base["exclusions"].copy()
        if shape is not None and "deficiency" in shape:
            exclusions.append("cross_region_trace_capacity")
        if not exclusions:
            retained.append(identity)
        candidates.append({
            "id": identity, "structure": structure,
            "paths": _path_coverage(paths, base, k),
            "base": base, "shape": shape, "exclusions": exclusions,
        })
    status = "resource_unresolved" if limit else {0: "conflict", 1: "resolved"}.get(
        len(retained), "evidence_unresolved"
    )
    return report | limit | {"status": status, "retained": sorted(retained), "seed": obs["seed_fragment_id"],
                     "input_ordinals": ordinals, "raw_reads": raw, "work": work,
                     "flow": {literal: {"sources": hits, "visit_count": len(hits),
                                        "read_count": len({i for i, _, _ in hits}),
                                        "fragment_count": len({raw[i]["fragment_id"] for i, _, _ in hits})}
                              for literal, hits in sorted(flow.items())},
                     "candidates": sorted(candidates, key=lambda row: row["id"])}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("case")
    parser.add_argument("--morphology", action="store_true")
    parser.add_argument("--sampling-capacity", choices=list(SamplingCapacity),
                        help="molecules per registered path/copy/start slot (default: one-per-slot)")
    args = parser.parse_args()
    try:
        result = predict(args.panel, args.case, args.morphology, sampling_capacity=args.sampling_capacity)
    except (SphereFlowError, ValueError, OSError, EOFError, KeyError, TypeError) as error:
        parser.error(str(error))
    json.dump(result, sys.stdout, separators=(",", ":"))
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
