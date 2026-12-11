"""Materialize the public #169 fixtures and independently score their predictions."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, isclose, prod
from pathlib import Path

from helixatlas_sphere.cross_region_joint import assay_scope
from scripts.m1_4_small_batch.generation import Reject, _fastq, _mates, materialize_case, mother
from scripts.m1_4_small_batch.protocol import BOUNDS, K, read_json, write_json
from scripts.m1_4_small_batch.reference import evaluate, molecules
from scripts.m1_4_small_batch.scoring import _compare_arm, grade, replay_hidden

DOMAIN = "issue-169-public-development-v1"
CAPACITY = "unlimited"
DEVELOPMENT_ALPHA = Fraction(1, 20)
CALIBRATION_DESIGNS = {
    "bounded": [["1", "1", "1", "1"], ["3/2", "1", "1", "1"], ["2/3", "1", "1", "1"]],
    "interaction": [["1", "1", "1", "1"], ["4", "1", "1", "4"], ["1/4", "1", "1", "1/4"]],
}


def _odds(values):
    a, b, c, d = map(Fraction, values)
    return a * d / (b * c)


def _factor(rows):
    odds = [_odds(row) for row in rows]
    return max(max(odds), 1 / min(odds))


def _fixture_shapes(grid):
    forward = [4, 2, 2, 4]
    reverse = [2, 4, 4, 2]
    for label, counts, origins, context in (
        ("positive-a", forward, [2], "bounded"),
        ("positive-b", reverse, [1], "bounded"),
        ("interaction", forward, [1, 2], "interaction"),
        ("sparse", [2, 1, 1, 2], [2], "bounded"),
    ):
        rows = [(phase, grid[start]) for start in ("cross-a", "cross-b")
                for phase, count in enumerate(counts) for _ in range(count)]
        yield label, 3, rows, [rows for _ in origins], origins, context
    a, b = grid["cross-a"], grid["cross-b"]
    yield "geometry", 1, [(0, a), (0, b)], [[(0, a), (0, b)]], [1], "bounded"
    a, b, c = (grid[name] for name in ("left", "middle", "right"))
    rows = [(0, a), (0, b), (0, c)]
    yield "equivalent", 1, rows, [[(1, a), (1, b), (2, c)], rows], [0, 1], "bounded"


def materialize(root):
    root.mkdir()
    anonymous, calibration, scoring = (root / name for name in ("anonymous", "calibration", "scoring"))
    for directory in (anonymous, calibration, scoring):
        directory.mkdir()
    for attempt in range(1, 21):
        try:
            forks, grid, paths, _ = mother(DOMAIN, "single-island", attempt)
        except Reject:
            continue
        break
    else:
        raise RuntimeError("the public development grammar did not yield a fixture")

    control_design = calibration / "control-design.json"
    write_json(control_design, {
        "source": "issue-169 independently specified finite sampling designs",
        "interaction_rates_by_context": CALIBRATION_DESIGNS,
    })
    index = {}
    for number, (label, copies, rows, alternatives, origins, context) in enumerate(_fixture_shapes(grid), 1):
        case = f"a{number:024x}"
        index[label] = case
        ids = [f"f{i:03d}" for i in range(len(rows))]
        order = ids.copy()
        reads = [(fragment, _mates(paths[phase], *starts))
                 for fragment, (phase, starts) in zip(ids, rows, strict=True)]
        if label in {"positive-a", "interaction"}:
            # One identical technical replay. Both sources have the same FASTQ bytes.
            order.append(order[0])
            reads.append(reads[0])
        spec = {
            "r1": "1.fq", "r2": "2.fq", "forks": forks | {"marginal_copies": copies},
            "seed_fragment_id": order[0], "assay_starts": list(grid.values()),
            "sampling_context": f"{DOMAIN}/{context}",
            "fragments": {f: {"orientation": "FR", "library_span_bp": list(BOUNDS),
                              "observed_span_bp": None} for f in order},
        }
        materialize_case(anonymous, {"case": case, "spec": spec,
                                    "fastq": [_fastq(reads, mate) for mate in (0, 1)]})
        factor = _factor(CALIBRATION_DESIGNS[context])
        write_json(calibration / f"{case}.json", {
            "schema": "helixatlas-cross-region-calibration-v1",
            "source": f"control-design.json#{context}",
            "source_sha256": sha256(control_design.read_bytes()).hexdigest(),
            "scope_sha256": assay_scope(spec, K),
            "independent_molecules_and_starts": True,
            "start_bounds": [{"starts": grid[start], "max_interaction_odds_factor": float(factor)}
                             for start in ("cross-a", "cross-b")],
        })
        write_json(scoring / f"{case}.json", {
            "construction": [
                {"x": x, "order": order, "origins": {
                    f: {"phase": phase, "starts": starts, "copy": 0}
                    for f, (phase, starts) in zip(ids, origins_by_fragment, strict=True)
                }} for x, origins_by_fragment in zip(origins, alternatives, strict=True)
            ],
            "expected_model_identifiability": {
                "equivalent": "observational_equivalence",
                "interaction": "calibrated_bias_overlap",
                "geometry": "shared_hard_geometry",
            }.get(label, "separable_conditional_model"),
            "control_context": context,
        })
    write_json(root / "cases.json", {"domain": DOMAIN, "attempt": attempt, "cases": index})
    return index


def _literal_tables(reference):
    """Independently project the literal oracle's copy slots across hard-legal candidates."""
    regions = reference["regions"]
    choices = defaultdict(set)
    for key in reference["legal"]:
        row = reference["candidates"][key]
        for fragment, slots in row["pair_slots"].items():
            for path, _, a, b in slots:
                sequence = row["possible_read_edge_coverage"][path]["sequence"]
                if not all(start <= lo and hi <= start + 150
                           for start, (lo, hi) in zip((a, b), regions, strict=True)):
                    choices[fragment].add(None)
                else:
                    cell = tuple(sequence[lo:hi] for lo, hi in regions)
                    choices[fragment].add(((a, b), cell))
    return choices


def _calibration_check(reference, spec, calibration, truth, control_design):
    # Control rates are declared independently of case origins. Compare the recorded
    # bounds against the full calibration design and verify both biased aliases.
    context = truth["control_context"]
    rates = control_design["interaction_rates_by_context"][context]
    factor = _factor(rates)
    if not all(Fraction(str(row["max_interaction_odds_factor"])) == factor
               for row in calibration["start_bounds"]):
        raise ValueError("calibration bounds do not reproduce the control design")
    if calibration["source"] != f"control-design.json#{context}":
        raise ValueError("calibration source context differs")
    if truth["expected_model_identifiability"] == "calibrated_bias_overlap":
        m = spec["forks"]["marginal_copies"]
        vectors = []
        for x, weights in zip((1, 2), (rates[1], rates[0]), strict=True):
            weighted = [c * Fraction(w) for c, w in zip((x, m - x, m - x, x), weights, strict=True)]
            vectors.append([w / sum(weighted) for w in weighted])
        if len(reference["legal"]) != 2 or vectors[0] != vectors[1]:
            raise ValueError("the biased construction does not generate the same distribution")


def _exact_probabilities(counts, odds):
    """Independent rational oracle for the public, small start tables."""
    a, b, c, d = counts
    weights = {
        x: Fraction(comb(a + b, x) * comb(c + d, a + c - x)) * odds**x
        for x in range(max(0, a - d), min(a + b, a + c) + 1)
    }
    return {x: weight / sum(weights.values()) for x, weight in weights.items()}


def _exact_support(tables, odds, bounds):
    observed = sum(counts[0] for counts in tables)
    nominal = prod(_exact_probabilities(counts, odds)[counts[0]] for counts in tables)
    tails = []
    for direction in (-1, 1):
        distributions = [_exact_probabilities(counts, odds * bound**direction)
                         for counts, bound in zip(tables, bounds, strict=True)]
        tails.append(sum(
            prod(weight for _, weight in combination)
            for combination in product(*(dist.items() for dist in distributions))
            if direction * (sum(x for x, _ in combination) - observed) >= 0
        ))
    return nominal, *tails, min(1, 2 * min(tails))


def score(root, label, prediction):
    case = read_json(root / "cases.json")["cases"][label]
    directory = root / "anonymous" / case
    truth = read_json(root / "scoring" / f"{case}.json")
    calibration_path = root / "calibration" / f"{case}.json"
    calibration = read_json(calibration_path)
    spec = read_json(directory / f"{case}.json")
    reference = evaluate(directory, case, CAPACITY, allow_sampling_context=True)
    replays = replay_hidden(directory, case, truth["construction"], CAPACITY, reference,
                            allow_sampling_context=True)
    cases = set(reference["candidates"])
    legal = set(reference["legal"])
    expected_ids = {row["candidate"] for row in replays}
    decision = prediction["decision"]
    reported = set(prediction["hard_legal"])
    failures = []
    if prediction["alpha"] != float(DEVELOPMENT_ALPHA):
        failures.append("development_alpha_mismatch")
    if prediction["arm"] not in {"C", "D"}:
        failures.append("unknown_arm")
    if decision["status"] == "resource_unresolved":
        unassessed = prediction["hard_unassessed"]
        if isinstance(unassessed, dict):
            bounds = unassessed["phase_parameter_x_inclusive"]
            unassessed = [key for key, row in reference["candidates"].items() if bounds[0] <= row["x"] <= bounds[1]]
        pending = set(unassessed)
        common = prediction["common"]
        evaluated = set() if common is None else {row["id"] for row in common["candidates"]}
        if not (evaluated <= cases and pending == cases - evaluated and pending
                and len(unassessed) == len(pending) and reported == legal & evaluated
                and len(prediction["hard_legal"]) == len(reported) and decision["candidate"] is None
                and not prediction["soft_support"] and set(prediction["soft_unassessed"]) == reported):
            failures.append("invalid_resource_receipt")
        if common is None and (decision["reason"] not in {"candidate_budget", "molecule_budget"}
                               or not isinstance(prediction["hard_unassessed"], dict)):
            failures.append("invalid_pre_catalog_resource_receipt")
        if common is not None and (
            common["status"] != "resource_unresolved" or common["limit"] != decision["reason"]
            or common["unassessed"] != prediction["hard_unassessed"]
            or len(common["candidates"]) != len(evaluated) or set(common["retained"]) != reported
            or {row["id"] for row in common["candidates"] if not row["exclusions"]} != reported
        ):
            failures.append("invalid_partial_common_receipt")
        return {"outcome": "incorrect" if failures else "resource_unresolved",
                "failures": failures, "legal_phase_parameters": sorted(reference["candidates"][key]["x"] for key in legal)}

    if reported != legal or prediction["hard_unassessed"]:
        failures.append("hard_legal_set_mismatch")
    common = prediction["common"]
    # Both #169 arms include the fuller #163 D receipt, even when soft inference is off.
    base_grade = grade(common, legal, cases)
    pairs, _ = molecules(directory)
    failures.extend(_compare_arm(common, "D", base_grade, reference, None, pairs))
    control_design = root / "calibration" / "control-design.json"
    if calibration["source_sha256"] != sha256(control_design.read_bytes()).hexdigest():
        failures.append("calibration_source_digest_mismatch")
    _calibration_check(reference, spec, calibration, truth, read_json(control_design))
    if prediction["calibration"] != calibration | {"sha256": sha256(calibration_path.read_bytes()).hexdigest()}:
        failures.append("calibration_receipt_mismatch")

    table_vectors = []
    expected_ambiguous = []
    if legal:
        options = _literal_tables(reference)
        by_start = defaultdict(lambda: defaultdict(list))
        expected_local = []
        for fragment, all_options in options.items():
            if all_options == {None}:
                expected_local.append(fragment)
            elif None in all_options or len(all_options) != 1:
                expected_ambiguous.append(fragment)
            else:
                (starts, cell), = all_options
                by_start[starts][cell].append(fragment)
        association = prediction["association"]
        if (sorted(expected_local) != association["local_only_fragment_ids"]
                or sorted(expected_ambiguous) != sorted(association["ambiguous"])):
            failures.append("cross_region_partition_mismatch")
        forks = spec["forks"]
        cells = list(product(*(sorted(side) for side in forks["branches"])))
        expected_strata = []
        for starts, sources in sorted(by_start.items()):
            groups = [sorted(sources[cell]) for cell in cells]
            a, b, c, d = counts = list(map(len, groups))
            rows, columns = [a + b, c + d], [a + c, b + d]
            informative = all(rows + columns)
            expected_strata.append({
                "starts": list(starts), "counts": counts, "fragment_ids_by_cell": groups,
                "row_margins": rows, "column_margins": columns, "informative": informative,
            })
            if informative:
                table_vectors.append((starts, counts))
        if association["strata"] != expected_strata or association["cells"] != list(map(list, cells)):
            failures.append("cross_region_count_mismatch")

    support = prediction["soft_support"]
    exact_compatible, odds_intervals = set(), {}
    if support:
        factors = {tuple(row["starts"]): Fraction(str(row["max_interaction_odds_factor"]))
                   for row in calibration["start_bounds"]}
        if set(support) != legal or prediction["arm"] != "D" or len(table_vectors) < 2 or expected_ambiguous:
            failures.append("soft_candidate_inventory_mismatch")
        for key, actual in support.items():
            if key not in legal:
                continue
            x = reference["candidates"][key]["x"]
            other = spec["forks"]["marginal_copies"] - x
            odds = Fraction(x, other)**2
            bounds = [factors[start] for start, _ in table_vectors]
            exact = _exact_support([counts for _, counts in table_vectors], odds, bounds)
            if exact[-1] > DEVELOPMENT_ALPHA / len(legal):
                exact_compatible.add(key)
            odds_intervals[key] = [(odds / bound, odds * bound) for bound in bounds]
            fields = ("nominal_conditional_table_likelihood", "lower_tail_upper_bound",
                      "upper_tail_upper_bound", "compatibility_p_upper_bound")
            if not all(isclose(actual[field], expected, rel_tol=1e-11, abs_tol=1e-14)
                       for field, expected in zip(fields, exact, strict=True)):
                failures.append("conditional_support_mismatch")

    selected = decision["candidate"]
    if decision["status"] == "hard_resolved":
        outcome = "correct" if {selected} == legal == expected_ids else "incorrect"
    elif decision["status"] == "statistical_preference":
        separated = all(any(u < p or q < l for (l, u), (p, q) in zip(
            odds_intervals[left], odds_intervals[right], strict=True
        )) for left, right in combinations(odds_intervals, 2))
        outcome = "correct" if selected in legal and {selected} == expected_ids and (
            truth["expected_model_identifiability"] == "separable_conditional_model"
            and exact_compatible == {selected} and separated
        ) else "incorrect"
    elif decision["status"] == "evidence_unresolved" and selected is None:
        outcome = "evidence_unresolved"
    else:
        outcome = "incorrect"
    return {
        "outcome": "incorrect" if failures else outcome,
        "failures": failures, "identifiability": truth["expected_model_identifiability"],
        "legal_phase_parameters": sorted(reference["candidates"][key]["x"] for key in legal),
        "origin_phase_parameters": sorted(row["x"] for row in replays),
        "independent_fastq_replays": len(replays),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    fixtures = commands.add_parser("materialize")
    fixtures.add_argument("directory", type=Path)
    scoring = commands.add_parser("score")
    scoring.add_argument("directory", type=Path)
    scoring.add_argument("label")
    scoring.add_argument("prediction", type=Path)
    args = parser.parse_args()
    if args.command == "materialize":
        result = materialize(args.directory)
    else:
        result = score(args.directory, args.label, read_json(args.prediction))
    print(json.dumps(result, sort_keys=True))
    if result.get("outcome") == "incorrect":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
