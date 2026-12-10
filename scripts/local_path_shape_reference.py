"""Independent exhaustive scorer for the registered M1.4 development panel."""

from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path

from helixatlas_sphere.sampling_capacity import SamplingCapacity

from .repeat_loop_reference import COMPLEMENT, _pairs_for_case, _score


def _id(paths: list) -> str:
    return sha256(json.dumps(sorted(paths), separators=(",", ":")).encode()).hexdigest()


def _injective(options: dict) -> bool:
    """Enumerate distinct original-molecule assignments, smallest option sets first."""
    rows = sorted(options.values(), key=len)

    def exhaust(index: int, occupied: set) -> bool:
        if index == len(rows):
            return True
        return any(exhaust(index + 1, occupied | {slot}) for slot in rows[index] - occupied)

    return exhaust(0, set())


def _connected(intervals: tuple, fragments: list, seed: str) -> bool:
    reached = {fragments.index(seed)}
    pending = list(reached)
    while pending:
        low, high = intervals[pending.pop()]
        for index, (left, right) in enumerate(intervals):
            if index not in reached and low < right and left < high:
                pending.append(index)
                reached.add(index)
    return len(reached) == len(fragments)


def _fits(options: dict, capacity: SamplingCapacity) -> bool:
    if capacity == SamplingCapacity.UNLIMITED:
        return all(options.values())
    return _injective(options)


def _joint_conflict(options: dict) -> dict:
    """Reduce an infeasible unit-capacity assignment to a conflicting subset."""
    remaining = options.copy()
    for fragment in sorted(options):
        subset = {key: slots for key, slots in remaining.items() if key != fragment}
        if not _injective(subset):
            remaining = subset
    return {"fragment_ids": sorted(remaining),
            "slots": sorted(set().union(*remaining.values()))}


def _exhaust(paths: list, pairs: dict, case: dict, capacity: SamplingCapacity, *,
             explain: bool) -> dict:
    all_joint = {f: set() for f in pairs}
    intervals = {f: set() for f in pairs}
    marginal = [{f: set() for f in pairs} for _ in range(2)]
    pair_evidence = {f: [] for f in pairs}
    layout = case.get("assay_starts")
    for path_index, (seq, copies) in enumerate(sorted(paths)):
        for fragment, reads in pairs.items():
            constraint = case["fragments"][fragment]
            score = _score(seq, reads, constraint)
            left, right = score["mates"]
            for first, second, _ in score["accepted"]:
                a, b = left[first][1], right[second][1]
                if layout is not None and [a, b] not in layout:
                    if explain:
                        pair_evidence[fragment].append({
                            "path_index": path_index, "mates": [left[first], right[second]],
                            "span_bp": b - a + 150, "exclusions": ["unregistered_sampling_slot"],
                        })
                    continue
                intervals[fragment].add((min(a, b), max(a, b) + 150))
                if layout is not None:
                    all_joint[fragment].update((path_index, copy, a, b) for copy in range(copies))
            if explain:
                pair_evidence[fragment].extend({
                    "path_index": path_index, "mates": [left[i], right[j]],
                    "span_bp": span, "exclusions": reasons,
                } for i, j, span, reasons in score["rejected"])
            for a, b in layout or ():
                if any(bounds is not None and not bounds[0] <= b - a + 150 <= bounds[1]
                       for bounds in (constraint["library_span_bp"], constraint["observed_span_bp"])):
                    continue
                for mate, (place, hits) in enumerate(((("+", a, a + 150), left),
                                                     (("-", b, b + 150), right))):
                    if place in hits:
                        marginal[mate][fragment].update((path_index, copy, a, b) for copy in range(copies))
    connected = any(_connected(row, list(intervals), case["seed_fragment_id"])
                    for row in product(*intervals.values()))
    failed_mates = [
        i for i, options in enumerate(marginal, 1) if not _fits(options, capacity)
    ] if layout is not None else []
    base = connected and not failed_mates
    full = base and (layout is None or _fits(all_joint, capacity))
    result = {"base": base, "legal": full,
              "compatible_outer_intervals": {f: sorted(rows) for f, rows in intervals.items()}}
    if explain:
        missing = sorted(f for f, choices in intervals.items() if not choices)
        base_exclusions = []
        if missing:
            base_exclusions.append("missing_compatible_pair")
        elif not connected:
            base_exclusions.append("no_connected_assignment")
        if failed_mates:
            base_exclusions.append("local_mate_coverage_capacity")
        joint_exclusions = ["cross_region_trace_capacity"] if base and not full else []
        result |= {
            "exclusions": {"C": base_exclusions, "D": base_exclusions + joint_exclusions},
            "missing_pair_fragment_ids": missing,
            "rejected_pair_placements": {f: pair_evidence[f] for f in missing},
            "failed_mates": failed_mates,
        }
        if joint_exclusions:
            result["joint_conflict"] = _joint_conflict(all_joint)
    return result


def _regenerate(directory: Path, case: dict, hidden: dict, pairs: dict, ordinals: dict,
                capacity: SamplingCapacity) -> dict:
    paths = {sha256(seq.encode()).hexdigest(): (seq, copies) for seq, copies in hidden["paths"]}
    if hidden["origins"].keys() != pairs.keys():
        raise ValueError("generation sources must cover exactly the physical fragment IDs")
    used = set()
    rows = [[], []]
    for fragment, origin in hidden["origins"].items():
        sequence, copies = paths[origin["path_sha256"]]
        a, b = origin["starts"]
        slot = (origin["path_sha256"], origin["copy"], a, b)
        if not 0 <= origin["copy"] < copies or (capacity == SamplingCapacity.ONE_PER_SLOT and slot in used):
            raise ValueError("hidden origins exceed the registered sampling capacity")
        used.add(slot)
        if "assay_starts" in case and [a, b] not in case["assay_starts"]:
            raise ValueError("hidden origin is outside the public fork assay")
        recovered = [sequence[a:a + 150], sequence[b:b + 150][::-1].translate(COMPLEMENT)]
        for mate, read in enumerate(recovered, 1):
            row = f"@{fragment}/{mate}\n{read}\n+\n{'I' * 150}\n"
            rows[mate - 1].extend((i, row) for i in ordinals[fragment])
        known = _score(sequence, pairs[fragment], case["fragments"][fragment])
        left, right = known["mates"]
        if not any(left[i] == ("+", a, a + 150) and right[j] == ("-", b, b + 150)
                   for i, j, _ in known["accepted"]):
            raise ValueError("hidden insert geometry must be observable-compatible")
    hashes = {}
    for key, records in zip(("r1", "r2"), rows, strict=True):
        raw = "".join(record for _, record in sorted(records)).encode()
        if raw != (directory / case[key]).read_bytes():
            raise ValueError("each hidden generation must replay the identical raw FASTQ bytes")
        hashes[case[key]] = sha256(raw).hexdigest()
    return {"hidden_structure": _id(hidden["paths"]), "reconstructed_fastq_sha256": hashes}


def _grade(prediction: dict, legal: set, catalog: set) -> dict:
    kept = set(prediction["retained"])
    excluded = {row["id"] for row in prediction.get("candidates", ()) if row["exclusions"]}
    unevaluated = catalog - kept - excluded
    lost = legal & excluded
    status = prediction["status"]
    expected_status = {0: "conflict", 1: "resolved"}.get(len(kept), "evidence_unresolved")
    if status == "resource_unresolved":
        outcome = status
    elif (status != expected_status or lost or unevaluated or kept & excluded
          or not kept or (len(kept) == 1 and kept != legal)):
        outcome = "incorrect"
    elif len(kept) == 1:
        outcome = "correct"
    else:
        outcome = "evidence_unresolved"
    return {"outcome": outcome, "retained": sorted(kept), "excluded": sorted(excluded),
            "unevaluated": sorted(unevaluated), "false_exclusions": sorted(lost),
            "extra_explanations": sorted(kept - legal),
            "retained_legal_count": len(kept & legal), "legal_count": len(legal)}


def score_panel(panel: Path, generation: Path, predictions: dict | None = None, *,
                sampling_capacity: SamplingCapacity | str | None = None, case_id: str | None = None) -> dict:
    capacity = SamplingCapacity.ONE_PER_SLOT if sampling_capacity is None else SamplingCapacity(sampling_capacity)
    explain = sampling_capacity is not None
    frozen = json.loads(generation.read_text())["cases"]
    panel_bytes = panel.read_bytes()
    config = json.loads(panel_bytes)
    registered, budget = config["cases"], config["max_candidates"]
    if set(registered) != frozen.keys():
        raise ValueError("generation and anonymous panel case IDs differ")
    if type(budget) is not int or not 1 <= budget <= 64:
        raise ValueError("invalid candidate budget")
    if case_id is not None:
        if case_id not in registered:
            raise ValueError(f"unknown case: {case_id}")
        registered = [case_id]
    cases = {}
    for case_id in registered:
        spec = frozen[case_id]
        count = len(spec["catalog"])
        if count > budget:
            cases[case_id] = {"status": "resource_unresolved", "limit": "candidate_budget",
                              "registered_candidates": count}
            continue
        case = json.loads(panel.with_name(f"{case_id}.json").read_text())
        for name, digest in spec["anonymous_sha256"].items():
            if sha256(panel.with_name(name).read_bytes()).hexdigest() != digest:
                raise ValueError(f"frozen observation bytes changed: {name}")
        pairs, ordinals = _pairs_for_case(case, panel.parent)
        labels = [_regenerate(panel.parent, case, hidden, pairs, ordinals, capacity)
                  for hidden in spec["hidden"]]
        if len({row["hidden_structure"] for row in labels}) != len(labels):
            raise ValueError("hidden alternatives must differ structurally")
        checked = {_id(paths): _exhaust(paths, pairs, case, capacity, explain=explain)
                   for paths in spec["catalog"]}
        legal = {key for key, row in checked.items() if row["legal"]}
        base = {key for key, row in checked.items() if row["base"]}
        if (not legal or not {label["hidden_structure"] for label in labels} <= legal or len(checked) != count
                or (capacity == SamplingCapacity.ONE_PER_SLOT
                    and (set(spec["registered_legal"]) != legal or set(spec["registered_C"]) != base))):
            raise ValueError(f"exhaustive scoring disagrees with frozen registration for {case_id}")
        result = {"candidates": checked, "base_compatible": sorted(base), "legal": sorted(legal),
                  "hidden_replays": labels}
        if explain:
            result |= {"anonymous_sha256": spec["anonymous_sha256"], "input_ordinals": ordinals}
        if predictions is not None:
            paired = predictions[case_id]
            grades = {arm: _grade(paired[arm], legal, set(checked)) for arm in ("C", "D")}
            expected = {"C": base, "D": legal}
            failures = []
            for arm, row in paired.items():
                if row.get("sampling_capacity", SamplingCapacity.ONE_PER_SLOT) != capacity:
                    failures.append({"arm": arm, "reason": "sampling_capacity_mismatch"})
                if row["status"] == "resource_unresolved":
                    continue
                kept = set(row["retained"])
                if kept != expected[arm] or row["case"] != case_id or row["morphology"] != (arm == "D"):
                    failures.append({"arm": arm, "expected": sorted(expected[arm]), "retained": sorted(kept)})
                if {candidate["id"] for candidate in row["candidates"]} != checked.keys():
                    failures.append({"arm": arm, "reason": "candidate_catalog_mismatch"})
                for candidate in row["candidates"]:
                    if candidate["id"] not in checked:
                        continue
                    reference = checked[candidate["id"]]["compatible_outer_intervals"]
                    for fragment in candidate["base"]["fragments"]:
                        fragment_id = fragment["fragment_id"]
                        found = {tuple(placement["outer_path_interval"])
                                 for placement in fragment["placement_pairs"]
                                 if not placement["exclusions"]}
                        if found != set(reference[fragment_id]):
                            failures.append({"arm": arm, "candidate": candidate["id"],
                                             "fragment": fragment_id, "reason": "placement_mismatch"})
            if all(row["status"] != "resource_unresolved" for row in paired.values()):
                c_base, d_base = ([(candidate["base"], candidate["paths"])
                                   for candidate in paired[arm]["candidates"]] for arm in ("C", "D"))
                if c_base != d_base or paired["C"]["flow"] != paired["D"]["flow"]:
                    failures.append({"reason": "shared_evidence_mismatch"})
            result |= {"grades": grades, "counterexamples": failures,
                       "equal_quality_and_coverage": (
                           not failures and grades["C"] == grades["D"]
                           and grades["C"]["outcome"] not in {"incorrect", "resource_unresolved"}
                       )}
        cases[case_id] = result

    report = {"cases": cases}
    if explain:
        report |= {"sampling_capacity": capacity.value, "panel_sha256": sha256(panel_bytes).hexdigest()}
    if predictions is not None:
        report["counts_by_arm"] = {
            arm: dict(Counter(case["grades"][arm]["outcome"] if "grades" in case else case["status"]
                              for case in cases.values()))
            for arm in ("C", "D")
        }
        report["stop_promotion"] = any(
            case["counterexamples"]
            or any(g["outcome"] == "incorrect" or g["false_exclusions"] for g in case["grades"].values())
            for case in cases.values() if "grades" in case
        )
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("generation", type=Path)
    parser.add_argument("--predictions", type=Path)
    parser.add_argument("--case", help="score one registered case")
    parser.add_argument("--sampling-capacity", choices=list(SamplingCapacity),
                        help="molecules per registered path/copy/start slot (default: one-per-slot)")
    args = parser.parse_args()
    predictions = None
    if args.predictions:
        opener = gzip.open if args.predictions.suffix == ".gz" else open
        with opener(args.predictions, "rt") as stream:
            predictions = json.load(stream)
    report = score_panel(args.panel, args.generation, predictions,
                         sampling_capacity=args.sampling_capacity, case_id=args.case)
    print(json.dumps(report, indent=2, sort_keys=True))
    if report.get("stop_promotion"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
