"""Compare the sealed predictions with independent feasible sets and replay origins."""

from collections import Counter, defaultdict
from hashlib import sha256
from math import prod

from .protocol import K, MAX_CANDIDATES, READ
from .reference import _component, molecules, observation, rc

COMMON_WORK = {"candidates_expanded", "expanded_path_states", "mate_prefix_checks", "exact_mate_placements",
               "pair_geometry_checks", "window_assignments", "seed_windows", "local_slot_checks",
               "local_slot_edges_examined", "raw_state_visits"}
SHAPE_WORK = {"shape_placement_checks", "shape_slot_edges_examined"}
TARGETS = {"G": {1}, "K": {2}, "R": {1, 2}, "E": {0, 1}}
INCOMPLETE = {"resource_unresolved", "not_started", "worker_failed", "malformed_prediction_receipt"}


def replay_hidden(directory, case, hidden, capacity, reference, *,
                  allow_sampling_context=False, max_candidates=MAX_CANDIDATES):
    spec, pairs, ordinals, phases, catalog, grid = observation(
        directory, case, allow_sampling_context=allow_sampling_context, max_candidates=max_candidates
    )
    replays = []
    for record in hidden:
        x, order, origins = (record[key] for key in ("x", "order", "origins"))
        candidate = next((key for key, (i, _) in catalog.items() if i == x), None)
        if candidate not in reference["legal"] or origins.keys() != pairs.keys():
            raise ValueError("hidden construction is absent from the independently legal set")
        if any([i for i, f in enumerate(order) if f == fragment] != slots for fragment, slots in ordinals.items()):
            raise ValueError("hidden replay ordinal mapping differs")
        rows = [[], []]
        topology = dict(catalog[candidate][1])
        occupied = {}
        connected = {}
        for fragment in order:
            origin = origins[fragment]
            path = phases[origin["phase"]]
            copy, (a, b) = origin["copy"], origin["starts"]
            slot = path, copy, a, b
            if ((a, b) not in grid or not 0 <= copy < topology.get(path, 0)
                    or (capacity == "one-per-slot" and occupied.get(slot, fragment) != fragment)):
                raise ValueError("invalid copy, grid or capacity in a hidden origin")
            occupied[slot] = fragment
            connected[fragment] = (a, b + READ)
            reads = path[a:a + READ], rc(path[b:b + READ])
            for mate in range(2):
                rows[mate].append(f"@{fragment}/{mate + 1}\n{reads[mate]}\n+\n{'I' * READ}\n")
        seed = spec["seed_fragment_id"]
        reached, pending = {seed}, [seed]
        while pending:
            low, high = connected[pending.pop()]
            for fragment, (left, right) in connected.items():
                if fragment not in reached and left < high and low < right:
                    reached.add(fragment)
                    pending.append(fragment)
        if reached != pairs.keys():
            raise ValueError("selected hidden origins are disconnected from the seed")
        hashes = {}
        for key, lines in zip(("r1", "r2"), rows, strict=True):
            recovered = "".join(lines).encode("ascii")
            if recovered != (directory / spec[key]).read_bytes():
                raise ValueError("hidden source did not reconstruct the exact anonymous FASTQ bytes")
            hashes[key] = sha256(recovered).hexdigest()
        replays.append({"candidate": candidate, "x": x, "fastq_sha256": hashes, "source_assignments": origins})
    if len({row["candidate"] for row in replays}) != len(replays):
        raise ValueError("hidden source candidate representations are duplicated")
    return replays


def grade(prediction, legal, catalog):
    status = prediction["status"]
    retained = set(prediction.get("retained", ()))
    if status in INCOMPLETE:
        return {"outcome": status, "false_exclusions": [], "retained": sorted(retained),
                "unassessed": sorted(catalog)}
    missing = legal - retained
    expected_status = {0: "conflict", 1: "resolved"}.get(len(retained), "evidence_unresolved")
    if missing or not retained <= catalog or status != expected_status or (
        status == "resolved" and retained != legal
    ) or status == "conflict":
        outcome = "incorrect_assertion"
    elif retained > legal:
        outcome = "conservative_unresolved"
    elif len(legal) > 1:
        outcome = "exact_equivalence_class"
    else:
        outcome = "correct_unique"
    return {"outcome": outcome, "false_exclusions": sorted(missing), "retained": sorted(retained), "unassessed": []}


def _list(row, field):
    value = row[field]
    if not isinstance(value, list):
        raise ValueError(f"{field} must be a list")
    return value


def _integers(values, size):
    if not isinstance(values, list) or len(values) != size or any(type(value) is not int for value in values):
        raise ValueError(f"expected {size} integer coordinates or indices")
    return tuple(values)


def _coords(row, field, size=2):
    return _integers(_list(row, field), size)


def _difference(actual, expected):
    """Keep a first missing and unexpected record, including surplus repeated records."""
    seen, wanted = Counter(actual), Counter(expected)
    return {"missing": min(wanted - seen, default=None),
            "unexpected": min(seen - wanted, default=None)} if seen != wanted else None


def _raw_mates(row, pairs, reference):
    indices = {}
    for index, source in enumerate(row["raw_reads"]):
        fragment, mate = source["fragment_id"], source["mate"]
        if type(mate) is not int:
            raise ValueError("raw mate number must be an integer")
        token = (fragment, mate)
        if fragment not in pairs or mate not in (1, 2) or token in indices:
            return indices, {"fragment": fragment, "mate": mate, "raw_read_index": index}
        read_id = f"{fragment}/{mate}"
        if (source["read_id"], source["header"], source["sequence"], source["quality"]) != (
            read_id, f"@{read_id}", pairs[fragment][mate - 1], "I" * READ
        ):
            return indices, {"fragment": fragment, "mate": mate, "raw_read_index": index}
        indices[token] = index
    if missing := {(fragment, mate) for fragment in pairs for mate in (1, 2)} - indices.keys():
        fragment, mate = min(missing)
        return indices, {"fragment": fragment, "mate": mate, "missing_raw_mate": True}
    for field, expected in (("input_ordinals", reference["input_ordinals"]), ("seed", reference["seed"]),
                            ("regions", list(map(list, reference["regions"]))),
                            ("registered_candidates", len(reference["candidates"])),
                            ("candidate_budget", reference.get("candidate_budget", MAX_CANDIDATES))):
        if row[field] != expected:
            return indices, {"field": field, "expected": expected, "reported": row[field]}
    return indices, None


def _raw_flow_failure(flow, pairs, raw_indices):
    sources = defaultdict(list)
    width = K + 1
    for fragment, (first, second) in pairs.items():
        for offset in range(READ - K):
            stop = offset + width
            sources[first[offset:stop]].append((raw_indices[fragment, 1], "+", (offset, stop)))
            sources[rc(second[offset:stop])].append((raw_indices[fragment, 2], "-", (offset, stop)))
    if diff := _difference(flow.keys(), sources.keys()):
        return {"literal_inventory": diff}
    fragments = {index: fragment for (fragment, _), index in raw_indices.items()}
    for literal in sorted(sources):
        item, expected = flow[literal], sources[literal]
        reported = []
        for index, strand, interval in _list(item, "sources"):
            if type(index) is not int:
                raise ValueError("flow read index must be an integer")
            reported.append((index, strand, _integers(interval, 2)))
        if diff := _difference(reported, expected):
            return {"literal": literal, "sources": diff}
        visits = {index for index, _, _ in expected}
        for field, count in (("visit_count", len(expected)), ("read_count", len(visits)),
                             ("fragment_count", len({fragments[index] for index in visits}))):
            if type(item[field]) is not int or item[field] != count:
                return {"literal": literal, "field": field, "expected": count, "reported": item[field]}
    return None


def _resolve_pair(indices, placements):
    first, second = _integers(indices, 2)
    if not (0 <= first < len(placements[0]) and 0 <= second < len(placements[1])):
        return None
    return placements[0][first], placements[1][second]


def _literal_placements(fragments, evidence, raw_indices):
    """Resolve receipt indices against independently scanned occurrences and geometry."""
    by_fragment = {row["fragment_id"]: row for row in fragments}
    if diff := _difference((row["fragment_id"] for row in fragments), evidence.keys()):
        return {}, {"fragment_inventory": diff}
    all_placements = {}
    for fragment, literal in evidence.items():
        row = by_fragment[fragment]
        placements = []
        for mate, entries in enumerate(_list(row, "mate_placements"), 1):
            if mate > 2 or not isinstance(entries, list):
                raise ValueError("mate_placements must contain two lists")
            hits = []
            for entry in entries:
                hit = (entry["path_index"], entry["strand"], *_coords(entry, "path_interval"))
                if (type(entry["path_index"]) is not int or type(entry["read_index"]) is not int
                        or type(entry["mate"]) is not int
                        or (entry["fragment_id"], entry["mate"], entry["read_id"], entry["read_index"],
                            _coords(entry, "original_interval"), _coords(entry, "interval")) !=
                        (fragment, mate, f"{fragment}/{mate}", raw_indices[fragment, mate], (0, READ), (0, READ))):
                    return {}, {"fragment": fragment, "mate": mate, "misattributed_placement": entry}
                hits.append(hit)
            expected = [(item["path_index"], *hit) for item in literal for hit in item[f"r{mate}_matches"]]
            if diff := _difference(hits, expected):
                return {}, {"fragment": fragment, "mate": mate, "mate_placements": diff}
            placements.append(hits)
        if len(placements) != 2:
            raise ValueError("mate_placements must contain two lists")
        wanted = {
            tuple((item["path_index"], *hit) for hit in pair["mates"]): pair
            for item in literal for pair in item["pairs"]
        }
        seen = []
        for entry in _list(row, "placement_pairs"):
            physical = _resolve_pair(_list(entry, "placement_indices"), placements)
            if physical is None or physical not in wanted:
                return {}, {"fragment": fragment, "invalid_pair": entry, "resolved_mates": physical}
            left, right = physical
            pair_ref = wanted[physical]
            for field, value in (
                ("path_index", left[0]),
                ("outer_path_interval", [min(left[2], right[2]), max(left[3], right[3])]),
                ("orientation", "".join("F" if hit[1] == "+" else "R" for hit in physical)),
                ("r2_minus_r1_start_steps", right[2] - left[2]),
                ("outer_path_steps", pair_ref["span_bp"] - K),
                ("implied_span_bp", pair_ref["span_bp"]),
                ("exclusions", pair_ref["exclusions"]),
            ):
                if entry[field] != value:
                    return {}, {"fragment": fragment, "field": field, "pair": physical,
                                "expected": value, "reported": entry[field]}
            seen.append(physical)
        if diff := _difference(seen, wanted.keys()):
            return {}, {"fragment": fragment, "pair_placements": diff}
        all_placements[fragment] = placements
    return all_placements, None


def _interval_relation(interval, seed_interval):
    low, high = interval
    start, end = seed_interval
    if max(low, start) >= min(high, end):
        return "disjoint"
    return {
        (False, False): "within", (True, False): "extends_left",
        (False, True): "extends_right", (True, True): "extends_both",
    }[low < start, high > end]


def _window_exclusions(expected, seed):
    if not expected["pair_slots"][seed]:
        return ["seed_no_compatible_placement_pair"]
    return ["no_connected_assignment"] if expected["connected_coordinate_witness"] is None else []


def _window_failure(window, expected, placements, seed):
    # Copy aliases share a physical pair. Keep distinct paths and mate coordinates.
    options = {
        fragment: {((path, "+", a, a + READ), (path, "-", b, b + READ)): (path, 0, a, b)
                   for path, _, a, b in slots}
        for fragment, slots in expected["pair_slots"].items()
    }
    seed_pairs = options[seed]
    missing = sorted(fragment for fragment, pairs in options.items() if not pairs)
    others = sorted(fragment for fragment, pairs in options.items() if fragment != seed and pairs)
    for field, want in (("seed_fragment_id", seed), ("missing_pair_fragment_ids", missing),
                        ("exclusions", _window_exclusions(expected, seed))):
        got = sorted(_list(window, field)) if isinstance(want, list) else window[field]
        if got != want:
            return {"field": field, "expected": want, "reported": got}

    seen_seeds = set()
    # Valid per-fragment choices, no duplicate selections, and the product count
    # establish exhaustiveness without materializing a second Cartesian product.
    alternative_count = prod(len(options[fragment]) for fragment in others)
    for initial in _list(window, "initial_windows"):
        indices = _list(initial, "seed_placement_indices")
        pair = _resolve_pair(indices, placements[seed])
        if pair not in seed_pairs or pair in seen_seeds:
            return {"fragment": seed, "field": "seed_placement_indices", "reported": indices,
                    "resolved_mates": pair, "duplicate": pair in seen_seeds}
        seen_seeds.add(pair)
        seed_slot = seed_pairs[pair]
        initial_interval = seed_slot[2], seed_slot[3] + READ
        reported = _coords(initial, "initial_path_interval")
        if reported != initial_interval:
            return {"fragment": seed, "field": "initial_path_interval", "expected": initial_interval,
                    "reported": reported}

        seen = set()
        work = Counter()
        for index, alternative in enumerate(_list(initial, "alternatives")):
            context = {"seed_placement_indices": indices, "alternative": index}
            choices = alternative["fragment_placement_indices"]
            if not isinstance(choices, dict):
                raise ValueError("fragment_placement_indices must be an object")
            if diff := _difference(choices.keys(), others):
                return {**context, "field": "fragment_placement_indices", "fragment_inventory": diff}
            selection = {seed: seed_slot}
            for fragment in others:
                chosen = _resolve_pair(choices[fragment], placements[fragment])
                if chosen not in options[fragment]:
                    return {**context, "fragment": fragment, "field": "fragment_placement_indices",
                            "reported": choices[fragment], "resolved_mates": chosen}
                selection[fragment] = options[fragment][chosen]
            assignment = tuple(selection.values())
            if assignment in seen:
                return {**context, "field": "alternatives", "duplicate_selection": True}
            seen.add(assignment)

            reached = _component(selection, seed, work)
            unlinked = sorted(selection.keys() - reached)
            reachable = (min(selection[f][2] for f in reached), max(selection[f][3] + READ for f in reached))
            relations = {f: _interval_relation((selection[f][2], selection[f][3] + READ), initial_interval)
                         for f in others}
            compatible = not (missing or unlinked)
            if type(alternative["compatible"]) is not bool:
                raise ValueError("window alternative compatible must be boolean")
            for field, got, want in (
                ("unlinked_fragment_ids", sorted(_list(alternative, "unlinked_fragment_ids")), unlinked),
                ("reachable_path_interval", _coords(alternative, "reachable_path_interval"), reachable),
                ("relations_to_seed", alternative["relations_to_seed"], relations),
                ("compatible", alternative["compatible"], compatible),
            ):
                if got != want:
                    return {**context, "field": field, "expected": want, "reported": got}
        if len(seen) != alternative_count:
            return {"seed_placement_indices": indices, "field": "alternatives",
                    "expected_count": alternative_count, "reported_count": len(seen)}
    if diff := _difference(seen_seeds, seed_pairs.keys()):
        return {"fragment": seed, "field": "initial_windows", "seed_pairs": diff}
    return None


def _same_common(c, d):
    fields = ("candidate_budget", "registered_candidates", "regions", "seed", "input_ordinals", "raw_reads", "flow")
    if any(c[key] != d[key] for key in fields):
        return False
    base = lambda report: [(row["id"], row["base"], row["paths"]) for row in report["candidates"]]
    return (base(c) == base(d) and all(c["work"][key] == d["work"][key] for key in COMMON_WORK)
            and all(c["work"][key] == 0 for key in SHAPE_WORK))


def _slot_failure(receipt, expected, *, require_conflict, finite):
    if receipt is None:
        return {"missing_fragment_ids": sorted(expected)}
    options = {f: {_integers(slot, 4) for slot in slots} for f, slots in receipt["slot_options"].items()}
    if options.keys() != expected.keys():
        missing = sorted(expected.keys() - options.keys())
        return {"missing_fragment_ids": missing, "unexpected_fragment_ids": sorted(options.keys() - expected.keys()),
                "missing_fragment_slots": {fragment: expected[fragment] for fragment in missing}}
    for fragment, slots in options.items():
        if slots != {tuple(slot) for slot in expected[fragment]} or len(slots) != len(receipt["slot_options"][fragment]):
            return {"fragment": fragment, "expected_slots": expected[fragment], "reported_slots": sorted(slots)}
    if require_conflict:
        bad = receipt.get("deficiency", {})
        fragments = set(bad.get("fragment_ids", ()))
        slots = {_integers(row, 4) for row in bad.get("slots", ())}
        if ("witness" not in receipt and fragments and fragments <= options.keys() and len(fragments) > len(slots)
                and (finite or not slots) and set().union(*(options[f] for f in fragments)) == slots
                and len(fragments) == len(bad["fragment_ids"]) and len(slots) == len(bad["slots"])):
            return None
        return {"invalid_deficiency": bad}
    if "witness" in receipt and "deficiency" not in receipt:
        witness = {f: _integers(slot, 4) for f, slot in receipt["witness"].items()}
        if (witness.keys() == options.keys() and all(slot in options[f] for f, slot in witness.items())
                and (not finite or len(set(witness.values())) == len(witness))):
            return None
    return {"invalid_witness": receipt.get("witness")}


def _cross_region_failure(support, expected, regions, raw_indices):
    # Project copy slots to physical mate coordinates before counting testimony.
    # A local alternative affects compulsory slots, but leaves observed support intact.
    traces = defaultdict(set)
    paths = expected["possible_read_edge_coverage"]
    for fragment, slots in expected["pair_slots"].items():
        for path, a, b in {(path, a, b) for path, _, a, b in slots}:
            if not all(start <= low < high <= start + READ for start, (low, high) in zip((a, b), regions, strict=True)):
                continue
            left, right = regions
            alleles = tuple(paths[path]["sequence"][low:high] for low, high in regions)
            mates = (
                (raw_indices[fragment, 1], "+", (left[0] - a, left[1] - a), tuple(left)),
                (raw_indices[fragment, 2], "-", (b + READ - right[1], b + READ - right[0]), tuple(right)),
            )
            traces[alleles].add((fragment, path, (a, b), mates))
    reported = {}
    for row in support:
        alleles = tuple(_list(row, "ordered_alleles"))
        if alleles in reported:
            return {"duplicate_alleles": alleles}
        reported[alleles] = row
    if diff := _difference(reported.keys(), traces.keys()):
        missing = min(traces.get(diff["missing"], ()), default=None)
        return {"allele_groups": diff, **({"fragment": missing[0], "expected_source": missing} if missing else {})}
    for alleles, sources in sorted(traces.items()):
        row = reported[alleles]
        received = []
        for source in _list(row, "sources"):
            path = source["path_index"]
            mates = []
            for item in _list(source, "sources"):
                if type(item["read_index"]) is not int:
                    raise ValueError("cross-region read index must be an integer")
                mates.append((item["read_index"], item["strand"], _coords(item, "original_interval"),
                              _coords(item, "path_interval")))
            if type(path) is not int:
                raise ValueError("cross-region path index must be an integer")
            received.append((source["fragment_id"], path, _coords(source, "starts"), tuple(mates)))
        if diff := _difference(received, sources):
            return {"ordered_alleles": alleles, "fragment": (diff["missing"] or diff["unexpected"])[0],
                    "cross_region_sources": diff}
        at_start = defaultdict(set)
        for fragment, _, starts, _ in sources:
            at_start[starts].add(fragment)
        distribution = [(_coords(item, "starts"), tuple(sorted(_list(item, "fragment_ids"))))
                        for item in _list(row, "start_distribution")]
        wanted = [(starts, tuple(sorted(fragments))) for starts, fragments in at_start.items()]
        if diff := _difference(distribution, wanted):
            return {"ordered_alleles": alleles, "start_distribution": diff}
        for field, count in (("molecule_count", len({source[0] for source in sources})),
                             ("distinct_start_count", len(at_start))):
            if type(row[field]) is not int:
                raise ValueError(f"{field} must be an integer")
            if row[field] != count:
                return {"ordered_alleles": alleles, "field": field, "expected": count, "reported": row[field]}
    return None


def _edge_failure(paths, reference, placements, raw_indices):
    reference_paths = reference["possible_read_edge_coverage"]
    if not isinstance(paths, list):
        raise ValueError("paths must be a list")
    if len(paths) != len(reference_paths):
        return {"reported_paths": len(paths), "expected_paths": len(reference_paths)}
    # Registered FR coordinates are fixed within each fragment. Every pair on
    # a member of the seed component is therefore an alternative in its window.
    window = {}
    for fragment in reference["seed_component_fragment_ids"]:
        mates = [defaultdict(set), defaultdict(set)]
        for path, start, end in reference["outer_intervals_by_path"][fragment]:
            pair = ((path, "+", start, start + READ), (path, "-", end - READ, end))
            for index, hit in enumerate(pair):
                mates[index][hit].add(pair)
        window[fragment] = mates
    for index, (actual, expected) in enumerate(zip(paths, reference_paths, strict=True)):
        if (actual["sequence"], actual["copies"]) != (expected["sequence"], expected["copies"]):
            return {"path_index": index, "path_identity_mismatch": True}
        for field in ("unobserved_edge_offsets", "ambiguously_covered_edge_offsets"):
            reported = actual[field]
            if not isinstance(reported, list) or any(type(offset) is not int for offset in reported):
                raise ValueError(f"{field} must be a list of integer offsets")
            differing = set(reported) ^ set(expected[field])
            if differing:
                edge = min(differing)
                by_edge = expected["possible_edge_fragment_ids"]
                return {"path_index": index, "field": field, "edge_offset": edge,
                        "expected_marked": edge in expected[field], "reported_marked": edge in reported,
                        "reference_fragment_ids": by_edge[edge] if 0 <= edge < len(by_edge) else []}
            if len(reported) != len(set(reported)):
                return {"path_index": index, "field": field, "duplicate_offsets": True}
        sources = []
        for item in _list(actual, "placement_coverage"):
            fragment, read_index = item["fragment_id"], item["read_index"]
            mate = {"+": 1, "-": 2}[item["strand"]]
            interval = _coords(item, "path_interval")
            hit = (index, item["strand"], *interval)
            location = item["mate_placement_index"]
            unique = item["uniquely_placed"]
            if type(location) is not int or type(read_index) is not int or type(unique) is not bool:
                raise ValueError("coverage indices must be integers and uniquely_placed must be boolean")
            alternatives = window[fragment][mate - 1] if fragment in window else {}
            expected_pairs = alternatives.get(hit, set())
            if (raw_indices.get((fragment, mate)) != read_index or _coords(item, "original_interval") != (0, READ)
                    or not expected_pairs or not 0 <= location < len(placements[fragment][mate - 1])
                    or placements[fragment][mate - 1][location] != hit):
                return {"path_index": index, "fragment": fragment, "misattributed_mate": item}
            reported_pairs = []
            for link in _list(item, "pair_placement_indices"):
                resolved = _resolve_pair(link, placements[fragment])
                if resolved is None:
                    return {"path_index": index, "fragment": fragment, "invalid_pair_reference": link}
                reported_pairs.append(resolved)
            diff = _difference(reported_pairs, expected_pairs)
            if unique != (len(alternatives) == 1) or diff:
                return {"path_index": index, "fragment": fragment, "mate": mate, "placement": hit,
                        "expected_uniquely_placed": len(alternatives) == 1, "reported_uniquely_placed": unique,
                        "pair_references": diff}
            sources.append((fragment, mate, *interval))
        if diff := _difference(sources, map(tuple, expected["mate_sources"])):
            return {"path_index": index, "mate_sources": diff,
                    "fragment": (diff["missing"] or diff["unexpected"])[0]}
    return None


def prediction_fields(row):
    """Check the receipt envelope before using a worker's claim of completion."""
    if not isinstance(row, dict):
        raise ValueError("prediction receipt must be an object")
    if row["status"] in INCOMPLETE:
        return
    for key, kind in {
        "status": str, "case": str, "morphology": bool, "sampling_capacity": str, "retained": list,
        "candidates": list, "candidate_budget": int, "registered_candidates": int, "regions": list,
        "seed": str, "input_ordinals": dict, "raw_reads": list, "flow": dict, "work": dict,
    }.items():
        if type(row[key]) is not kind:
            raise ValueError(f"{key} must be {kind.__name__}")
    if any(not isinstance(key, str) for key in row["retained"]):
        raise ValueError("retained candidate IDs must be strings")
    if any(type(row["work"][key]) is not int or row["work"][key] < 0 for key in COMMON_WORK | SHAPE_WORK):
        raise ValueError("work counters must be nonnegative integers")


def _compare_arm(row, arm, grade_row, reference, condition, pairs):
    failures = []
    case, capacity, catalog = (reference[key] for key in ("case", "capacity", "candidates"))
    base, legal = set(reference["base_compatible"]), set(reference["legal"])
    found = {item["id"]: item for item in row["candidates"]}
    if (not all(isinstance(key, str) for key in found) or row["case"] != case or row["morphology"] != (arm == "D")
            or row["sampling_capacity"] != capacity or found.keys() != catalog.keys()
            or len(found) != len(row["candidates"])):
        failures.append({"reason": "dispatch_or_catalog_mismatch", "arm": arm})
    target = base if arm == "C" else legal
    if (grade_row["outcome"] == "incorrect_assertion" or set(row["retained"]) != target
            or len(row["retained"]) != len(target)):
        failures.append({"reason": "candidate_decision_disagrees_with_reference", "arm": arm,
                         "candidate_ids": sorted(set(row["retained"]) ^ target)})
    raw_indices, raw_error = _raw_mates(row, pairs, reference)
    if raw_error is not None:
        return failures + [{"reason": "raw_mate_provenance_mismatch", "arm": arm, **raw_error}]
    if flow_error := _raw_flow_failure(row["flow"], pairs, raw_indices):
        failures.append({"reason": "raw_literal_flow_mismatch", "arm": arm, **flow_error})
    finite = capacity == "one-per-slot"
    for key in sorted(found.keys() & catalog.keys()):
        expected, actual = catalog[key], found[key]
        reported_base = actual["base"]
        if (not isinstance(actual["exclusions"], list) or not isinstance(reported_base["exclusions"], list)
                or not isinstance(reported_base["fragments"], list) or not isinstance(reported_base["window"], dict)
                or not isinstance(reported_base["local_flow"], list) or len(reported_base["local_flow"]) != 2
                or any(not isinstance(mate["slot_options"], dict) for mate in reported_base["local_flow"])):
            raise ValueError(f"invalid common evidence fields for candidate {key}")
        # The common stop reason comes from the independent window and the two marginal solves.
        common_exclusions = _window_exclusions(expected, reference["seed"])
        if expected["failed_mates"]:
            common_exclusions.append("local_mate_coverage_capacity")
        exclusions = common_exclusions.copy()
        if arm == "D" and key in base - legal:
            exclusions.append("cross_region_trace_capacity")
        x = expected["x"]
        other = len(catalog) - 1 - x
        phase_copies = [[x, other], [other, x]]
        for field, got, want in (("base.exclusions", reported_base["exclusions"], common_exclusions),
                                 ("exclusions", actual["exclusions"], exclusions),
                                 ("phase_copies", actual["structure"]["phase_copies"], phase_copies)):
            if got != want:
                failures.append({"reason": "candidate_evidence_mismatch", "arm": arm, "candidate": key,
                                 "field": field, "expected": want, "reported": got})
        placements, mismatch = _literal_placements(reported_base["fragments"], expected["pair_evidence"], raw_indices)
        if mismatch is not None:
            failures.append({"reason": "literal_FR_placement_mismatch", "arm": arm, "candidate": key, **mismatch})
        else:
            window = _window_failure(reported_base["window"], expected, placements, reference["seed"])
            if window is not None:
                failures.append({"reason": "seed_window_mismatch", "arm": arm, "candidate": key, **window})
            edge = _edge_failure(actual["paths"], expected, placements, raw_indices)
            if edge is not None:
                failures.append({"reason": "literal_occurrence_edge_coverage_mismatch", "arm": arm,
                                 "candidate": key, **edge})
        for mate, (receipt, slots) in enumerate(zip(reported_base["local_flow"], expected["marginal_slots"],
                                                    strict=True), 1):
            failure = _slot_failure(receipt, slots, require_conflict=mate in expected["failed_mates"], finite=finite)
            if failure is not None:
                failures.append({"reason": "local_mate_slot_certificate_mismatch", "arm": arm,
                                 "candidate": key, "mate": mate, **failure})
        if arm == "D" and key in base:
            shape = _slot_failure(actual["shape"], expected["required_cross_region_slots"],
                                  require_conflict=key not in legal, finite=finite)
            if shape is not None:
                failures.append({"reason": "invalid_or_missing_shape_slot_certificate", "arm": arm,
                                 "candidate": key, **shape})
            if actual["shape"] is not None:
                if "support" not in actual["shape"]:
                    raise ValueError(f"candidate {key} missing shape.support")
                support = _cross_region_failure(_list(actual["shape"], "support"), expected, reference["regions"], raw_indices)
                if support is not None:
                    failures.append({"reason": "cross_region_support_mismatch", "arm": arm,
                                     "candidate": key, **support})
        elif actual["shape"] is not None:
            failures.append({"reason": "unexpected_cross_region_evidence", "arm": arm, "candidate": key})
        if condition == "G" and key not in legal:
            observed = set()
            for fragment in expected["missing_pair_fragment_ids"]:
                placements = expected["pair_evidence"][fragment]
                starts = [{hit[1] for item in placements for hit in item[f"r{mate}_matches"] if hit[0] == strand}
                          for mate, strand in ((1, "+"), (2, "-"))]
                if all(len(coords) == 1 for coords in starts):
                    observed.add(tuple(next(iter(coords)) for coords in starts))
            if len(observed) < 2:
                failures.append({"reason": "G_lacks_two_observed_pair_witnesses", "arm": arm, "candidate": key})
    return failures


def compare(directory, condition, private, predictions, reference):
    legal, base, catalog = (set(reference[key]) for key in ("legal", "base_compatible", "candidates"))
    case, capacity = reference["case"], reference["capacity"]
    grades, work = {}, {}
    failures, evidence_errors = [], []
    pairs, _ = molecules(directory)
    expected_keys = {key for key, result in reference["candidates"].items() if result["x"] in TARGETS[condition]}
    if legal != expected_keys:
        failures.append({"reason": "registered_control_disagrees_with_reference", "expected_x": sorted(TARGETS[condition]),
                         "candidate_ids": sorted(legal ^ expected_keys)})
    if condition == "K" and {reference["candidates"][key]["x"] for key in base} != {1, 2}:
        failures.append({"reason": "K_lacks_capacity_discriminating_shared_base"})
    try:
        replays = replay_hidden(directory, case, private["hidden"], capacity, reference)
        if len(replays) != (2 if condition == "E" else 1) or (
            condition == "E" and {row["candidate"] for row in replays} != legal
        ):
            raise ValueError("hidden replay cardinality does not satisfy the registered control")
    except (KeyError, ValueError, IndexError) as error:
        replays = []
        failures.append({"reason": "source_replay_failed", "detail": str(error)})
    for arm, row in predictions.items():
        try:
            prediction_fields(row)
            if row["status"] == "malformed_prediction_receipt":
                raise ValueError(row["error"])
            grades[arm] = grade(row, legal, catalog)
            if row["status"] not in INCOMPLETE:
                arm_failures = _compare_arm(row, arm, grades[arm], reference, condition, pairs)
                if arm_failures:
                    grades[arm]["outcome"] = "incorrect_assertion"
                    failures.extend(arm_failures)
                work[arm] = {"common": {k: row["work"][k] for k in sorted(COMMON_WORK)},
                             "cross_region": {k: row["work"][k] for k in sorted(SHAPE_WORK)},
                             "explicit_cache_hits": 0}
        except (KeyError, ValueError, IndexError, TypeError, AttributeError) as error:
            reason = "malformed_prediction_receipt"
            evidence_errors.append({"reason": reason, "arm": arm, "detail": str(error)})
            grades[arm] = grade({"status": reason}, legal, catalog)
    complete = all(not row["unassessed"] for row in grades.values())
    if complete and not _same_common(predictions["C"], predictions["D"]):
        failures.append({"reason": "C_D_shared_evidence_mismatch"})
    return {"status": "counterexample" if failures else ("scored" if complete else "evidence_insufficient"),
            "condition": condition, "candidate_ids": sorted(catalog), "legal": sorted(legal),
            "shared_compatible": sorted(base), "grades": grades, "C_to_D": [grades[a]["outcome"] for a in ("C", "D")],
            "work": work, "hidden_replays": replays, "counterexamples": failures, "evidence_errors": evidence_errors}


def capacity_pair_failures(k, r):
    """Compare the capacity-invariant common proof in K and R for each arm."""
    failures = []
    for arm in ("C", "D"):
        first, second = k[arm], r[arm]
        if first["status"] in INCOMPLETE or second["status"] in INCOMPLETE:
            continue
        if any(first[key] != second[key] for key in ("regions", "seed", "input_ordinals", "raw_reads", "flow")):
            failures.append({"arm": arm, "reason": "K_R_shared_raw_evidence_differs"})
        before, after = ({row["id"]: row for row in p["candidates"]} for p in (first, second))
        if before.keys() != after.keys():
            failures.append({"arm": arm, "reason": "K_R_candidate_universe_differs"})
        for key in sorted(before.keys() & after.keys()):
            a, b = before[key], after[key]
            if (a["paths"] != b["paths"] or any(a["base"][field] != b["base"][field]
                    for field in ("fragments", "window")) or
                    [row["slot_options"] for row in a["base"]["local_flow"]] !=
                    [row["slot_options"] for row in b["base"]["local_flow"]]):
                failures.append({"arm": arm, "reason": "K_R_shared_candidate_evidence_differs", "candidate": key})
    return failures


def summarize(cases):
    counts = {}
    for condition in TARGETS:
        rows = [item for item in cases if item["condition"] == condition]
        counts[condition] = {"planned": len(rows), "statuses": dict(Counter(r["status"] for r in rows)), "arms": {}}
        for arm in ("C", "D"):
            ref_scored = [r for r in rows if "legal" in r and r["legal"]]
            graded = [r["grades"][arm]["outcome"] for r in ref_scored]
            arm_counts = dict(Counter(graded))
            counts[condition]["arms"][arm] = {
                "outcomes": arm_counts, "false_assertion_numerator": arm_counts.get("incorrect_assertion", 0),
                "false_assertion_denominator": len(ref_scored),
                "correct_unique_numerator": arm_counts.get("correct_unique", 0),
                "correct_unique_denominator": sum(len(r["legal"]) == 1 for r in ref_scored),
            }
    return counts
