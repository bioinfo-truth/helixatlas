"""Independent exhaustive scorer for the registered M1.4 development panel."""

from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path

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


def _exhaust(paths: list, pairs: dict, case: dict) -> dict:
    all_joint = {f: set() for f in pairs}
    intervals = {f: set() for f in pairs}
    marginal = [{f: set() for f in pairs} for _ in range(2)]
    layout = case.get("assay_starts")
    for seq, copies in paths:
        for fragment, reads in pairs.items():
            constraint = case["fragments"][fragment]
            score = _score(seq, reads, constraint)
            left, right = score["mates"]
            for first, second, _ in score["accepted"]:
                a, b = left[first][1], right[second][1]
                if layout is not None and [a, b] not in layout:
                    continue
                intervals[fragment].add((min(a, b), max(a, b) + 150))
                if layout is not None:
                    all_joint[fragment].update((seq, copy, a, b) for copy in range(copies))
            for a, b in layout or ():
                if any(bounds is not None and not bounds[0] <= b - a + 150 <= bounds[1]
                       for bounds in (constraint["library_span_bp"], constraint["observed_span_bp"])):
                    continue
                for mate, (place, hits) in enumerate(((("+", a, a + 150), left),
                                                     (("-", b, b + 150), right))):
                    if place in hits:
                        marginal[mate][fragment].update((seq, copy, a, b) for copy in range(copies))
    connected = any(_connected(row, list(intervals), case["seed_fragment_id"])
                    for row in product(*intervals.values()))
    base = connected and (layout is None or all(_injective(mate) for mate in marginal))
    full = connected and (layout is None or _injective(all_joint))
    return {"base": base, "legal": full,
            "compatible_outer_intervals": {f: sorted(rows) for f, rows in intervals.items()}}


def _regenerate(directory: Path, case: dict, hidden: dict, pairs: dict, ordinals: dict) -> dict:
    paths = {sha256(seq.encode()).hexdigest(): (seq, copies) for seq, copies in hidden["paths"]}
    if hidden["origins"].keys() != pairs.keys():
        raise ValueError("generation sources must cover exactly the physical fragment IDs")
    used = set()
    rows = [[], []]
    for fragment, origin in hidden["origins"].items():
        sequence, copies = paths[origin["path_sha256"]]
        a, b = origin["starts"]
        slot = (origin["path_sha256"], origin["copy"], a, b)
        if not 0 <= origin["copy"] < copies or slot in used:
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


def score_panel(panel: Path, generation: Path, predictions: dict | None = None) -> dict:
    frozen = json.loads(generation.read_text())["cases"]
    registered = json.loads(panel.read_text())["cases"]
    if set(registered) != frozen.keys():
        raise ValueError("generation and anonymous panel case IDs differ")
    cases = {}
    for case_id in registered:
        spec = frozen[case_id]
        case = json.loads(panel.with_name(f"{case_id}.json").read_text())
        for name, digest in spec["anonymous_sha256"].items():
            if sha256(panel.with_name(name).read_bytes()).hexdigest() != digest:
                raise ValueError(f"frozen observation bytes changed: {name}")
        pairs, ordinals = _pairs_for_case(case, panel.parent)
        labels = [_regenerate(panel.parent, case, hidden, pairs, ordinals) for hidden in spec["hidden"]]
        if len({row["hidden_structure"] for row in labels}) != len(labels):
            raise ValueError("hidden alternatives must differ structurally")
        checked = {_id(paths): _exhaust(paths, pairs, case) for paths in spec["catalog"]}
        legal = {key for key, row in checked.items() if row["legal"]}
        base = {key for key, row in checked.items() if row["base"]}
        if (not legal or set(spec["registered_legal"]) != legal or set(spec["registered_C"]) != base
                or not {label["hidden_structure"] for label in labels} <= legal
                or len(checked) != len(spec["catalog"])):
            raise ValueError(f"exhaustive scoring disagrees with frozen registration for {case_id}")
        result = {"candidates": checked, "base_compatible": sorted(base), "legal": sorted(legal),
                  "hidden_replays": labels}
        if predictions is not None:
            paired = predictions[case_id]
            grades = {arm: _grade(paired[arm], legal, set(checked)) for arm in ("C", "D")}
            expected = {"C": base, "D": legal}
            failures = []
            for arm, row in paired.items():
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
    if predictions is not None:
        report["counts_by_arm"] = {
            arm: dict(Counter(case["grades"][arm]["outcome"] for case in cases.values()))
            for arm in ("C", "D")
        }
        report["stop_promotion"] = any(
            case["counterexamples"]
            or any(g["outcome"] == "incorrect" or g["false_exclusions"] for g in case["grades"].values())
            for case in cases.values()
        )
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("generation", type=Path)
    parser.add_argument("--predictions", type=Path)
    args = parser.parse_args()
    predictions = None
    if args.predictions:
        opener = gzip.open if args.predictions.suffix == ".gz" else open
        with opener(args.predictions, "rt") as stream:
            predictions = json.load(stream)
    report = score_panel(args.panel, args.generation, predictions)
    print(json.dumps(report, indent=2, sort_keys=True))
    if report.get("stop_promotion"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
