"""Compare the sealed predictions with independent feasible sets and replay origins."""

from collections import Counter
from hashlib import sha256

from .protocol import READ
from .reference import observation, rc

COMMON_WORK = {"candidates_expanded", "expanded_path_states", "mate_prefix_checks", "exact_mate_placements",
               "pair_geometry_checks", "window_assignments", "seed_windows", "local_slot_checks",
               "local_slot_edges_examined", "raw_state_visits"}
SHAPE_WORK = {"shape_placement_checks", "shape_slot_edges_examined"}
TARGETS = {"G": {1}, "K": {2}, "R": {1, 2}, "E": {0, 1}}
INCOMPLETE = {"resource_unresolved", "not_started", "worker_failed", "malformed_prediction_receipt"}


def replay_hidden(directory, case, hidden, capacity, reference):
    spec, pairs, ordinals, phases, catalog, grid = observation(directory, case)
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


def _pairs(candidate):
    return {row["fragment_id"]: sorted({(pair["path_index"], *pair["outer_path_interval"])
                                       for pair in row["placement_pairs"] if not pair["exclusions"]})
            for row in candidate["base"]["fragments"]}


def _same_common(c, d):
    fields = ("candidate_budget", "registered_candidates", "regions", "seed", "input_ordinals", "raw_reads", "flow")
    if any(c[key] != d[key] for key in fields):
        return False
    base = lambda report: [(row["id"], row["base"], row["paths"]) for row in report["candidates"]]
    return (base(c) == base(d) and all(c["work"][key] == d["work"][key] for key in COMMON_WORK)
            and all(c["work"][key] == 0 for key in SHAPE_WORK))


def _shape_failure(shape, expected, *, require_conflict, finite):
    if shape is None:
        return {"missing_fragment_ids": sorted(expected)}
    options = {f: {tuple(slot) for slot in slots} for f, slots in shape["slot_options"].items()}
    if options.keys() != expected.keys():
        missing = sorted(expected.keys() - options.keys())
        return {"missing_fragment_ids": missing, "unexpected_fragment_ids": sorted(options.keys() - expected.keys()),
                "missing_fragment_slots": {fragment: expected[fragment] for fragment in missing}}
    for fragment, slots in options.items():
        if slots != {tuple(slot) for slot in expected[fragment]}:
            return {"fragment": fragment, "expected_slots": expected[fragment], "reported_slots": sorted(slots)}
    if require_conflict:
        bad = shape.get("deficiency", {})
        fragments = set(bad.get("fragment_ids", ()))
        slots = {tuple(row) for row in bad.get("slots", ())}
        if (fragments and fragments <= options.keys() and len(fragments) > len(slots)
                and set().union(*(options[f] for f in fragments)) == slots):
            return None
        return {"invalid_deficiency": bad}
    if "witness" in shape:
        witness = {f: tuple(slot) for f, slot in shape["witness"].items()}
        if (witness.keys() == options.keys() and all(slot in options[f] for f, slot in witness.items())
                and (not finite or len(set(witness.values())) == len(witness))):
            return None
    return {"invalid_witness": shape.get("witness")}


def _edge_failure(paths, reference_paths, reads):
    if not isinstance(paths, list):
        raise ValueError("paths must be a list")
    if len(paths) != len(reference_paths):
        return {"reported_paths": len(paths), "expected_paths": len(reference_paths)}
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
        for item in actual["placement_coverage"]:
            read_index = item["read_index"]
            if type(read_index) is not int or not 0 <= read_index < len(reads):
                raise ValueError("edge coverage read index is outside the raw mate array")
            source = reads[read_index]
            mate = {"+": 1, "-": 2}[item["strand"]]
            if (source["fragment_id"], source["mate"], item["original_interval"]) != (
                item["fragment_id"], mate, [0, READ]
            ):
                return {"path_index": index, "misattributed_mate": item}
            sources.append((item["fragment_id"], mate, *item["path_interval"]))
        expected_sources = set(map(tuple, expected["mate_sources"]))
        if set(sources) != expected_sources or len(sources) != len(expected_sources):
            return {"path_index": index, "missing_mate_sources": sorted(expected_sources - set(sources)),
                    "unexpected_mate_sources": sorted(set(sources) - expected_sources)}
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


def _compare_arm(row, arm, grade_row, reference, condition):
    failures = []
    case, capacity, catalog = (reference[key] for key in ("case", "capacity", "candidates"))
    base, legal = set(reference["base_compatible"]), set(reference["legal"])
    found = {item["id"]: item for item in row["candidates"]}
    if (not all(isinstance(key, str) for key in found) or row["case"] != case or row["morphology"] != (arm == "D")
            or row["sampling_capacity"] != capacity or found.keys() != catalog.keys()
            or len(found) != len(row["candidates"])):
        failures.append({"reason": "dispatch_or_catalog_mismatch", "arm": arm})
    target = base if arm == "C" else legal
    if grade_row["outcome"] == "incorrect_assertion" or set(row["retained"]) != target:
        failures.append({"reason": "candidate_decision_disagrees_with_reference", "arm": arm,
                         "candidate_ids": sorted(set(row["retained"]) ^ target)})
    for key in sorted(found.keys() & catalog.keys()):
        expected, actual = catalog[key], found[key]
        reported_base = actual["base"]
        if (not isinstance(actual["exclusions"], list) or not isinstance(reported_base["exclusions"], list)
                or not isinstance(reported_base["fragments"], list) or not isinstance(reported_base["window"], dict)
                or not isinstance(reported_base["local_flow"], list) or len(reported_base["local_flow"]) != 2
                or any(not isinstance(mate["slot_options"], dict) for mate in reported_base["local_flow"])):
            raise ValueError(f"invalid common evidence fields for candidate {key}")
        fits_base = not reported_base["exclusions"]
        if (fits_base != expected["base_compatible"] or (not actual["exclusions"]) != (key in row["retained"])
                or actual["structure"]["phase_copies"][0][0] != expected["x"]):
            failures.append({"reason": "candidate_evidence_mismatch", "arm": arm, "candidate": key})
        seen = _pairs(actual)
        for fragment, placements in expected["outer_intervals_by_path"].items():
            if seen.get(fragment) != sorted(map(tuple, placements)):
                failures.append({"reason": "literal_FR_placement_mismatch", "arm": arm,
                                 "candidate": key, "fragment": fragment})
        edge = _edge_failure(actual["paths"], expected["possible_read_edge_coverage"], row["raw_reads"])
        if edge is not None:
            failures.append({"reason": "literal_occurrence_edge_coverage_mismatch", "arm": arm,
                             "candidate": key, **edge})
        if arm == "D" and key in base:
            shape = _shape_failure(actual["shape"], expected["required_cross_region_slots"],
                                   require_conflict=key not in legal, finite=capacity == "one-per-slot")
            if shape is not None:
                failures.append({"reason": "invalid_or_missing_shape_slot_certificate", "arm": arm,
                                 "candidate": key, **shape})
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
                failures += _compare_arm(row, arm, grades[arm], reference, condition)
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
