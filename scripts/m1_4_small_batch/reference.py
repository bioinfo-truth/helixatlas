"""Literal reference for #163. It consumes anonymous inputs only."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from .protocol import BOUNDS, CASE_KEY, K, MAX_CANDIDATES, MAX_FRAGMENTS, READ, read_json

_RC = str.maketrans("ACGT", "TGCA")


def rc(sequence):
    return sequence[::-1].translate(_RC)


def _records(path, mate):
    lines = path.read_bytes().decode("ascii").splitlines()
    if len(lines) % 4:
        raise ValueError("incomplete FASTQ record")
    for header, sequence, separator, quality in zip(*(iter(lines),) * 4, strict=True):
        if (not header.startswith("@") or not header.endswith(f"/{mate}") or separator != "+"
                or len(sequence) != READ or not set(sequence) <= set("ACGT") or quality != "I" * READ):
            raise ValueError("expected the registered error-free PE150 FASTQ format")
        yield header[1:-2], sequence


def molecules(directory):
    pairs, ordinals = {}, {}
    for index, ((f1, a), (f2, b)) in enumerate(zip(_records(directory / "1.fq", 1),
                                                  _records(directory / "2.fq", 2), strict=True)):
        if f1 != f2 or pairs.setdefault(f1, (a, b)) != (a, b):
            raise ValueError("unpaired IDs or conflicting same-ID replay")
        ordinals.setdefault(f1, []).append(index)
    if not 1 <= len(pairs) <= MAX_FRAGMENTS:
        raise ValueError("physical fragment count outside registered bound")
    return pairs, ordinals


def candidate_matrix(spec):
    """Interpret the frozen matrix and derive the representation-invariant IDs."""
    forks = spec["forks"]
    left, right = (sorted(branch) for branch in forks["branches"])
    fixed = [forks[key] for key in ("prefix", "middle", "suffix")]
    if any(len(p) != 2 or len(set(p)) != 2 or len(p[0]) != len(p[1]) for p in (left, right)):
        raise ValueError("invalid equal-length branch pair")
    if any(not seq or set(seq) - set("ACGT") for seq in fixed + left + right):
        raise ValueError("invalid candidate literal")
    m = forks["marginal_copies"]
    if type(m) is not int or not 1 <= m < MAX_CANDIDATES:
        raise ValueError("invalid candidate count")
    phases = [fixed[0] + a + fixed[1] + b + fixed[2] for a, b in product(left, right)]
    rows = {}
    for x in range(m + 1):
        copies = (x, m - x, m - x, x)
        physical = sorted((bases, count) for bases, count in zip(phases, copies, strict=True) if count)
        identifier = sha256(json.dumps(physical, separators=(",", ":")).encode()).hexdigest()
        rows[identifier] = (x, physical)
    return phases, rows


def observation(directory, case, *, allow_sampling_context=False, max_candidates=MAX_CANDIDATES):
    if not CASE_KEY.fullmatch(case):
        raise ValueError("invalid anonymous key")
    panel = read_json(directory / "panel.json")
    if panel != {"k": K, "mate_length": READ, "max_candidates": max_candidates, "cases": [case]}:
        raise ValueError("invalid anonymous panel")
    spec = read_json(directory / f"{case}.json")
    fields = {"r1", "r2", "forks", "seed_fragment_id", "assay_starts", "fragments"}
    if allow_sampling_context and "sampling_context" in spec:
        fields.add("sampling_context")
    if set(spec) != fields or (
        spec["r1"], spec["r2"]
    ) != ("1.fq", "2.fq"):
        raise ValueError("invalid anonymous observation fields")
    pairs, ordinals = molecules(directory)
    if spec["fragments"].keys() != pairs.keys() or spec["seed_fragment_id"] not in pairs:
        raise ValueError("declared fragment IDs differ from input")
    if any(row != {"orientation": "FR", "library_span_bp": list(BOUNDS), "observed_span_bp": None}
           for row in spec["fragments"].values()):
        raise ValueError("geometry differs from the fixed FR library")
    phases, catalog = candidate_matrix(spec)
    if len(catalog) > max_candidates:
        raise ValueError("candidate count exceeds registered limit")
    grid = [tuple(row) for row in spec["assay_starts"]]
    if (not grid or any(len(set(column)) != len(grid) for column in zip(*grid, strict=True))
            or any(type(a) is not int or type(b) is not int or not 0 <= a <= b <= len(phases[0]) - READ
                   or not BOUNDS[0] <= b - a + READ <= BOUNDS[1] for a, b in grid)):
        raise ValueError("invalid public grid")
    return spec, pairs, ordinals, phases, catalog, set(grid)


def _hits(path, literal, work):
    # Scan both directions by position, including overlapping occurrences.
    opposite = rc(literal)
    result = []
    for offset in range(len(path) - READ + 1):
        work["literal_comparisons"] += 2
        text = path[offset:offset + READ]
        if text == literal:
            result.append(("+", offset, offset + READ))
        if text == opposite:
            result.append(("-", offset, offset + READ))
    return result


def _component(selection, seed, work):
    if seed not in selection:
        return set()
    reached = {seed}
    stack = [seed]
    while stack:
        _, _, a, b = selection[stack.pop()]
        for fragment, (_, _, p, q) in selection.items():
            work["window_overlap_tests"] += 1
            if fragment not in reached and a < q + READ and p < b + READ:
                reached.add(fragment)
                stack.append(fragment)
    return reached


def _connected(selection, seed, work):
    return bool(selection) and _component(selection, seed, work) == selection.keys()


def _assignments(options, finite, work):
    """Enumerate assignments in lexicographic order, pruning only occupied slots."""
    fragments = sorted(options, key=lambda f: (len(options[f]), f))
    occupied, selected = set(), {}

    def visit(index):
        if index == len(fragments):
            work["complete_assignments"] += 1
            yield selected.copy()
            return
        fragment = fragments[index]
        for slot in sorted(options[fragment]):
            work["slot_choices_tested"] += 1
            if finite and slot in occupied:
                continue
            selected[fragment] = slot
            if finite:
                occupied.add(slot)
            yield from visit(index + 1)
            if finite:
                occupied.remove(slot)
            del selected[fragment]

    yield from visit(0)


def _minimal_slot_conflict(options, work):
    subset = options.copy()
    for fragment in sorted(options):
        smaller = {f: slots for f, slots in subset.items() if f != fragment}
        if next(_assignments(smaller, True, work), None) is None:
            subset = smaller
    return {"fragment_ids": sorted(subset), "slots": sorted(set().union(*subset.values()))}


def _solve(paths, pairs, grid, regions, seed, finite, work):
    joint = {f: set() for f in pairs}
    marginals = [{f: set() for f in pairs} for _ in range(2)]
    evidence = {f: [] for f in pairs}
    for index, (path, copies) in enumerate(paths):
        for fragment, reads in pairs.items():
            first, last = [_hits(path, read, work) for read in reads]
            tests = []
            for left, right in product(first, last):
                work["paired_geometry_tests"] += 1
                s1, a, _ = left
                s2, b, _ = right
                span = max(a, b) - min(a, b) + READ
                reasons = []
                if (s1, s2) != ("+", "-") or b < a:
                    reasons.append("library_orientation")
                if not BOUNDS[0] <= span <= BOUNDS[1]:
                    reasons.append("library_span_bp")
                if (a, b) not in grid:
                    reasons.append("unregistered_sampling_slot")
                if not reasons:
                    joint[fragment].update((index, copy, a, b) for copy in range(copies))
                tests.append({"mates": [left, right], "span_bp": span, "exclusions": reasons})
            evidence[fragment].append({"path_index": index, "r1_matches": first, "r2_matches": last,
                                       "pairs": tests})
            for a, b in sorted(grid):
                for mate, (match, hits) in enumerate(((('+', a, a + READ), first), (('-', b, b + READ), last))):
                    work["marginal_slot_checks"] += 1
                    if match in hits:
                        marginals[mate][fragment].update((index, copy, a, b) for copy in range(copies))
    # Coordinate-only witness for shared feasibility, then solve the coupled problem.
    # Copy permutations cannot alter interval connectivity, so drop copies only here.
    coordinates = {f: {(i, 0, a, b) for i, _, a, b in slots} for f, slots in joint.items()}
    connected = next((row for row in _assignments(coordinates, False, work) if _connected(row, seed, work)), None)
    marginal_witnesses = [next(_assignments(options, finite, work), None) for options in marginals]
    base = connected is not None and all(w is not None for w in marginal_witnesses)
    witness = next((row for row in _assignments(joint, finite, work) if _connected(row, seed, work)), None)
    missing = sorted(f for f, slots in joint.items() if not slots)
    failed_mates = [m for m, row in enumerate(marginal_witnesses, 1) if row is None]
    conflicts = {}
    if finite:
        for mate in failed_mates:
            if all(marginals[mate - 1].values()):
                conflicts[f"mate{mate}"] = _minimal_slot_conflict(marginals[mate - 1], work)
        if base and witness is None and next(_assignments(joint, True, work), None) is None:
            conflicts["joint"] = _minimal_slot_conflict(joint, work)
    intervals = {f: sorted({(path, a, b + READ) for path, _, a, b in slots}) for f, slots in joint.items()}
    # The registered assay fixes coordinates for each FR pair. Path and copy
    # alternatives leave seed connectivity unchanged, even for excluded candidates.
    placed = {}
    for fragment, slots in coordinates.items():
        starts = {(a, b) for _, _, a, b in slots}
        if len(starts) > 1:
            raise ValueError("multiple FR coordinates outside the registered assay")
        if starts:
            a, b = next(iter(starts))
            placed[fragment] = (0, 0, a, b)
    in_window = _component(placed, seed, work)
    required = {
        f: sorted(slots) for f, slots in joint.items()
        if slots and all(a <= regions[0][0] and regions[0][1] <= a + READ
                         and b <= regions[1][0] and regions[1][1] <= b + READ for _, _, a, b in slots)
    }
    coverage = []
    for i, (path, copies) in enumerate(paths):
        by_edge = [set() for _ in range(len(path) - K)]
        localized, sources = set(), []
        for f in sorted(in_window):
            placements = intervals[f]
            for _, a, end in (row for row in placements if row[0] == i):
                for mate, start in enumerate((a, end - READ), 1):
                    sources.append((f, mate, start, start + READ))
                    if len(placements) == 1:
                        localized.update(range(start, start + READ - K))
                    for edge in range(start, start + READ - K):
                        by_edge[edge].add(f)
        coverage.append({"sequence": path, "copies": copies, "mate_sources": sorted(sources),
                         "possible_edge_fragment_ids": [sorted(ids) for ids in by_edge],
                         "unobserved_edge_offsets": [edge for edge, ids in enumerate(by_edge) if not ids],
                         "ambiguously_covered_edge_offsets": [edge for edge, ids in enumerate(by_edge)
                                                              if ids and edge not in localized]})
    return {"base_compatible": base, "legal": witness is not None, "pair_evidence": evidence,
            "pair_slots": {f: sorted(slots) for f, slots in joint.items()},
            "marginal_slots": [{f: sorted(slots) for f, slots in options.items()} for options in marginals],
            "required_cross_region_slots": required,
            "outer_intervals_by_path": intervals, "possible_read_edge_coverage": coverage,
            "seed_component_fragment_ids": sorted(in_window),
            "missing_pair_fragment_ids": missing, "failed_mates": failed_mates,
            "connected_coordinate_witness": connected, "marginal_witnesses": marginal_witnesses,
            "joint_witness": witness, "slot_conflicts": conflicts,
            "joint_infeasibility": ("no_connected_capacity_assignment" if base and witness is None else None)}


def evaluate(directory: Path, case: str, capacity: str, *,
             allow_sampling_context=False, max_candidates=MAX_CANDIDATES):
    if capacity not in {"one-per-slot", "unlimited"}:
        raise ValueError("unknown sampling capacity")
    spec, pairs, ordinals, _, catalog, grid = observation(
        directory, case, allow_sampling_context=allow_sampling_context, max_candidates=max_candidates
    )
    forks = spec["forks"]
    left = len(forks["prefix"])
    end_left = left + len(forks["branches"][0][0])
    right = end_left + len(forks["middle"])
    regions = ((left, end_left), (right, right + len(forks["branches"][1][0])))
    work = Counter()
    checked = {}
    for key, (x, paths) in catalog.items():
        work["candidates_expanded"] += 1
        checked[key] = {"x": x, **_solve(paths, pairs, grid, regions, spec["seed_fragment_id"],
                                         capacity == "one-per-slot", work)}
    return {"case": case, "capacity": capacity, "candidate_budget": max_candidates, "regions": regions, "seed": spec["seed_fragment_id"],
            "physical_fragments": len(pairs), "input_ordinals": ordinals,
            "cache_hits": 0, "candidates": checked, "work": dict(work),
            "base_compatible": sorted(key for key, row in checked.items() if row["base_compatible"]),
            "legal": sorted(key for key, row in checked.items() if row["legal"])}
