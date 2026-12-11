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
    if status in {"resource_unresolved", "not_started", "worker_failed"}:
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


def _validate_shape(shape, *, require_conflict, finite, pair_slots, full_witness):
    if shape is None or not shape["slot_options"]:
        return False
    options = {f: {tuple(slot) for slot in slots} for f, slots in shape["slot_options"].items()}
    if any(slots != {tuple(slot) for slot in pair_slots[f]} for f, slots in options.items()):
        return False
    if require_conflict:
        bad = shape.get("deficiency", {})
        fragments = set(bad.get("fragment_ids", ()))
        slots = {tuple(row) for row in bad.get("slots", ())}
        return (bool(fragments) and fragments <= options.keys() and len(fragments) > len(slots)
                and set().union(*(options[f] for f in fragments)) == slots)
    if "witness" not in shape or full_witness is None:
        return False
    witness = {f: tuple(slot) for f, slot in shape["witness"].items()}
    return (witness.keys() == options.keys() and all(slot in options[f] for f, slot in witness.items())
            and (not finite or len(set(witness.values())) == len(witness)))


def compare(directory, condition, private, predictions, reference):
    legal, base, catalog = (set(reference[key]) for key in ("legal", "base_compatible", "candidates"))
    case, capacity = reference["case"], reference["capacity"]
    grades = {arm: grade(row, legal, catalog) for arm, row in predictions.items()}
    failures = []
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
        if row["status"] in {"resource_unresolved", "not_started", "worker_failed"}:
            continue
        found = {item["id"]: item for item in row["candidates"]}
        if (row["case"] != case or row["morphology"] != (arm == "D")
                or row["sampling_capacity"] != capacity or found.keys() != catalog
                or len(found) != len(row["candidates"])):
            failures.append({"reason": "dispatch_or_catalog_mismatch", "arm": arm})
        if grades[arm]["outcome"] == "incorrect_assertion" or set(row["retained"]) != (base if arm == "C" else legal):
            failures.append({"reason": "candidate_decision_disagrees_with_reference", "arm": arm,
                             "candidate_ids": sorted(set(row["retained"]) ^ (base if arm == "C" else legal))})
        for key in sorted(found.keys() & catalog):
            expected = reference["candidates"][key]
            actual = found[key]
            fits_base = not actual["base"]["exclusions"]
            if (fits_base != expected["base_compatible"] or (not actual["exclusions"]) != (key in row["retained"])
                    or actual["structure"]["phase_copies"][0][0] != expected["x"]):
                failures.append({"reason": "candidate_evidence_mismatch", "arm": arm, "candidate": key})
            seen = _pairs(actual)
            for fragment, placements in expected["outer_intervals_by_path"].items():
                if seen.get(fragment) != sorted(map(tuple, placements)):
                    failures.append({"reason": "literal_FR_placement_mismatch", "arm": arm,
                                     "candidate": key, "fragment": fragment})
            if condition in {"K", "R"} and arm == "D" and key in base:
                if not _validate_shape(actual["shape"], require_conflict=key not in legal,
                                       finite=capacity == "one-per-slot", pair_slots=expected["pair_slots"],
                                       full_witness=expected["joint_witness"]):
                    failures.append({"reason": "invalid_or_missing_shape_slot_certificate", "arm": arm, "candidate": key})
            if condition == "G" and key not in legal:
                observed = set()
                for fragment in expected["missing_pair_fragment_ids"]:
                    placements = expected["pair_evidence"][fragment]
                    starts = [{hit[1] for row in placements for hit in row[f"r{mate}_matches"] if hit[0] == strand}
                              for mate, strand in ((1, "+"), (2, "-"))]
                    if all(len(rows) == 1 for rows in starts):
                        observed.add(tuple(next(iter(rows)) for rows in starts))
                if len(observed) < 2:
                    failures.append({"reason": "G_lacks_two_observed_pair_witnesses", "arm": arm, "candidate": key})
    complete = all(not row["unassessed"] for row in grades.values())
    if complete and not _same_common(predictions["C"], predictions["D"]):
        failures.append({"reason": "C_D_shared_evidence_mismatch"})
    work = {arm: {"common": {k: row["work"][k] for k in sorted(COMMON_WORK)},
                  "cross_region": {k: row["work"][k] for k in sorted(SHAPE_WORK)}, "explicit_cache_hits": 0}
            for arm, row in predictions.items() if "work" in row}
    return {"status": "counterexample" if failures else ("scored" if complete else "evidence_insufficient"),
            "condition": condition, "candidate_ids": sorted(catalog), "legal": sorted(legal),
            "shared_compatible": sorted(base), "grades": grades, "C_to_D": [grades[a]["outcome"] for a in ("C", "D")],
            "work": work, "hidden_replays": replays, "counterexamples": failures}


def capacity_pair_failures(k, r):
    """Compare the capacity-invariant common proof in K and R for each arm."""
    failures = []
    for arm in ("C", "D"):
        first, second = k[arm], r[arm]
        if "raw_reads" not in first or "raw_reads" not in second:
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
