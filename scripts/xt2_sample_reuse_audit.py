"""Independent correctness gate for the #145 public synthetic observations."""

import argparse
from collections import defaultdict
from copy import deepcopy
import json
from pathlib import Path

from scripts.xt2_sample_contract import GAP, INSERT, K, MAX_CHECKS, MAX_PLACEMENTS, READ, decode_observation, digest, encoded
from scripts.xt2_sample_reference import audit_certificate, placement_scan, raw_records, reference
from scripts.xt2_sample_run import PREDICTOR_FILES, ROOT, sha_file

PANEL = ROOT / "benchmarks/xt2-sample-v1"
PLAN = ROOT / "benchmarks/xt2-sample-reuse-145/plan.json"
EVIDENCE = ROOT / "results/xt2_sample_reuse_145_correctness.json"
METHOD_FILES = PREDICTOR_FILES + (
    "scripts/xt2_sample_reference.py", "scripts/xt2_sample_run.py",
    "scripts/xt2_sample_reuse_audit.py", "scripts/xt2_sample_reuse_timing.py", "uv.lock",
)


class Difference(ValueError):
    def __init__(self, field, expected, actual, **location):
        super().__init__(field)
        self.record = dict(location, field=field, expected=expected, actual=actual)


def equal(field, expected, actual, **location):
    # Compare the wire representation so nested booleans, integers and floats
    # stay distinct, while in-memory tuples can round-trip as JSON arrays.
    try:
        matches = encoded(expected) == encoded(actual)
    except (TypeError, ValueError):
        matches = False
    if not matches:
        raise Difference(field, expected, actual, **location)


def read_case(sample):
    raw = (PANEL / "input" / (sample["id"] + ".json")).read_bytes()
    equal("input_sha256", sample["sha256"], digest(raw), sample=sample["number"])
    return decode_observation(raw)


def scan_paths(paths, first, second):
    return {name: [[a - path["origin"], b - path["origin"], size]
                   for a, b, size in placement_scan(path["sequence"], first, second)]
            for name, path in paths.items()}


def check_rows(prediction):
    index = defaultdict(list)
    for row in prediction.get("checks", []):
        index[row["skeleton"], row["path"]].append(row)
    return index


def checked_placement_row(index, mode, path, placements, sources, location):
    def directed(positions):
        return {"orientation": "FR", "placements": positions}

    rows = index.get((location["skeleton"], path), [])
    site = dict(location, path=path)
    if len(rows) != 1:
        raise Difference(mode + "_check_rows", [directed(placements)],
                         [directed(row.get("placements")) for row in rows], **site)
    row, = rows
    equal(mode + "_placements", directed(placements), directed(row.get("placements")), **site)
    equal(mode + "_witness_molecules", sources, row.get("witness_molecules"), **site)
    return row


def replay_derived_row(row, source, paths, first, second):
    """Independently recover copy offsets by splitting the verified witness at N runs."""
    proof = row["coordinate_reuse"]
    own = source["path"]
    other, = set(paths) - {"one_with_repeat", own}
    sequence = paths[own]["sequence"]
    witness = paths["one_with_repeat"]["sequence"]
    # The registered development cases have contiguous islands, independently
    # reconstructed by reference(). This replay deliberately uses its stricter domain.
    bridge = "N" * GAP
    blocks = witness.split(bridge)
    block_starts = [sum(len(part) + len(bridge) for part in blocks[:index])
                    for index in range(len(blocks))]
    offsets = [start for start, part in zip(block_starts, blocks, strict=True) if part == sequence]
    equal("layout", [blocks[0], blocks[1], blocks[0]], blocks, skeleton=row["skeleton"])
    equal("other_island", sorted({sequence, paths[other]["sequence"]}), sorted(set(blocks)),
          skeleton=row["skeleton"])
    equal("other_island_anchor", False, any(paths[other]["sequence"].startswith(first[:K], index)
                                           for index in range(len(paths[other]["sequence"]))),
          skeleton=row["skeleton"])
    equal("proof", {"source_path": own, "offsets": offsets, "anchor": first[:K], "orientation": "FR",
                    "anchor_probes": 1}, proof, skeleton=row["skeleton"])
    equal("source_geometry", [READ, READ, first[INSERT - READ:]], [len(first), len(second),
                                                                 second[:2 * READ - INSERT]],
          skeleton=row["skeleton"])
    return sorted([start + a, start + b, insert] for a, b, insert in source["placements"] for start in offsets)


def check_original_certificate(payload, baseline, expected):
    # The frozen certificate already compares its main evidence as JSON. Its
    # graph and shape checks use numeric equality, so check those types here.
    sphere = baseline["sphere"]
    for key in ("segments", "edges", "branch_vertices", "join_vertices",
                "expanded_seed_windows", "anchor_read_segment_queries"):
        if type(sphere[key]) is not int:
            raise Difference("original_sphere." + key, "integer", sphere[key])
    segments = sphere["observed_segments"]
    equal("original_sphere.segment_ids", list(range(len(segments))), [row["id"] for row in segments])
    for signature, window in sphere["seed_windows"].items():
        if any(type(index) is not int for index in window):
            raise Difference("original_sphere.seed_windows", "integer segment IDs", window, skeleton=signature)
    # Each region of the four registered open cases has multiple observations,
    # making all D shape components (including density change) floats.
    for region, features in baseline.get("shape", {}).items():
        for key, value in features.items():
            if type(value) is not float:
                raise Difference("original_shape." + key, "float", value, region=region)
    equal("original_certificate", True, audit_certificate(payload, baseline, expected))


def audit_case(payload, baseline, reused):
    expected = reference(payload)
    equal("reference_open", "unresolved", expected["label"])
    equal("status", "unresolved", reused["status"])
    equal("reason", "both_compositions_feasible", reused["reason"])
    equal("hypotheses", expected["hypotheses"], reused["hypotheses"])
    equal("paths", expected["paths"], reused["paths"])
    original = check_rows(baseline)
    derived = check_rows(reused)
    records = raw_records(payload)
    sources = defaultdict(list)
    for identity, span, _, _ in records:
        sources[digest(span.encode())].append(identity)
    checked = set()
    molecules = []
    for identity, span, first, second in records:
        signature = digest(span.encode())
        location = {"molecule": identity, "skeleton": signature}
        own, = [name for name, members in expected["members"].items() if signature in members]
        other, = set(expected["members"]) - {own}
        scans = scan_paths(expected["paths"], first, second)
        equal("other_island", [], scans[other], path=other, **location)
        by_path = {}
        for path in (own, "one_with_repeat"):
            checked.add((signature, path))
            checked_placement_row(original, "original", path, scans[path], sorted(sources[signature]), location)
            by_path[path] = checked_placement_row(derived, "reused", path, scans[path],
                                                  sorted(sources[signature]), location)
        source = by_path[own]
        witness = by_path["one_with_repeat"]
        equal("source_scan_method", "prototype", source["method"], **location)
        equal("witness_method", "island_coordinates", witness["method"], **location)
        equal("overflow", [False, False], [source["overflow"], witness["overflow"]], **location)
        try:
            replay = replay_derived_row(witness, source, expected["paths"], first, second)
        except Difference as difference:
            difference.record.update(location, path="one_with_repeat")
            raise
        equal("independent_replay", scans["one_with_repeat"], replay, path="one_with_repeat", **location)
        domain = [[path, *position] for path in (own, "one_with_repeat") for position in scans[path]]
        equal("original_domain", domain, baseline["domains"].get(signature), **location)
        equal("reused_domain", domain, reused["domains"].get(signature), **location)
        molecules.append(dict(location, orientation="FR", domain=domain, exhaustive_scan=scans,
                              replayed_witness=replay, overflow=False))

    for mode, index in (("original", original), ("reused", derived)):
        for signature, path in sorted(index.keys() - checked):
            raise Difference(mode + "_unexpected_check_rows", [], index[signature, path],
                             molecule=next(iter(sources[signature]), None), skeleton=signature, path=path)

    check_original_certificate(payload, baseline, expected)
    comparable = deepcopy(reused)
    for row in comparable["checks"]:
        if row["path"] == "one_with_repeat":
            del row["coordinate_reuse"]
            row["method"] = "prototype"
    work = comparable["work"]
    counts = {key: work.pop(key) for key in
              ("coordinate_derivations", "witness_scan_fallbacks", "other_island_anchor_probes")}
    equal("reuse_work", {"coordinate_derivations": 8, "witness_scan_fallbacks": 0,
                         "other_island_anchor_probes": 8}, counts)
    equal("original_scan_calls", 16, baseline["work"]["prototype_calls"])
    equal("reuse_scan_calls", 8, work["prototype_calls"])
    equal("limit_budget", baseline["work"]["budget_used"], work["budget_used"])
    # Adjust the certified counts on the expected side. Arithmetic on the
    # observed counts could silently turn booleans into integers.
    derivations = counts["coordinate_derivations"]
    expected_reuse = dict(
        baseline,
        work=baseline["work"] | {key: baseline["work"][key] - derivations
                                 for key in ("advanced_pair_checks", "prototype_calls")},
        verification_count=baseline["verification_count"] - derivations,
    )
    equal("prediction_fields", sorted(expected_reuse), sorted(comparable))
    for key in sorted(expected_reuse):
        equal(key, expected_reuse[key], comparable[key])
    for key, count in (("island", 8), ("one_with_repeat", 11)):
        equal(key + "_placement_total", count, sum(
            len(row["placements"]) for row in reused["checks"]
            if (row["path"] == "one_with_repeat") == (key == "one_with_repeat")
        ))
    return {
        "hypotheses": reused["hypotheses"], "status": reused["status"], "reason": reused["reason"],
        "geometry": {"orientation": "FR", "read_bp": READ, "insert_bp": INSERT}, "molecules": molecules,
        "paths": {name: dict({k: v for k, v in path.items() if k != "sequence"},
                             length=len(path["sequence"]), sha256=digest(path["sequence"].encode()))
                  for name, path in reused["paths"].items()},
        "source_ledger": reused["source_ledger"], "derivations": [
            row for row in reused["checks"] if row["method"] == "island_coordinates"
        ], "observed_starts": reused["start_support"], "budget_limit": MAX_CHECKS, "placement_limit": MAX_PLACEMENTS,
        "baseline_work": baseline["work"], "reuse_work": reused["work"],
    }


def method_hashes():
    paths = [ROOT / name for name in METHOD_FILES] + sorted((ROOT / "helixatlas_sphere").glob("*.py"))
    return {str(path.relative_to(ROOT)): sha_file(path) for path in paths}


def correct(plan=None):
    from helixatlas_path.xt2_sample import predict

    if plan is None:
        plan = json.loads(PLAN.read_bytes())
    report = dict(issue=145, plan_sha256=sha_file(PLAN), method_sha256=method_hashes(), cases=[])
    for sample in plan["samples"]:
        for arm in "CD":
            scope = {"sample": sample["number"], "input_sha256": sample["sha256"], "arm": arm}
            try:
                payload = read_case(sample)
                baseline, _ = predict(payload, arm)
                reused, _ = predict(payload, arm, reuse_open_witness=True)
                evidence = audit_case(payload, baseline, reused)
                report["cases"].append(dict(scope, **evidence))
            except Difference as difference:
                report["first_difference"] = dict(scope, **{
                    key: value for key, value in difference.record.items() if key not in scope
                })
                return report
            except (ValueError, TypeError, IndexError, KeyError) as error:
                report["first_difference"] = dict(scope, error_type=type(error).__name__, detail=str(error))
                return report
    report["passed"] = True
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = correct()
    with args.output.open("x") as handle:
        json.dump(report, handle, indent=2, sort_keys=True)
        handle.write("\n")
    if not report.get("passed"):
        parser.exit(1, f"Correctness mismatch recorded in {args.output}\n")


if __name__ == "__main__":
    main()
