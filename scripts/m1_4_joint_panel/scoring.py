"""Score sealed predictions with the independent #163 literal and exact-rational references."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isclose

from scripts.m1_4_small_batch.joint_reference import _exact_support, _literal_tables
from scripts.m1_4_small_batch.protocol import digest, read_json
from scripts.m1_4_small_batch.reference import evaluate, molecules
from scripts.m1_4_small_batch.scoring import _compare_arm, grade, prediction_fields, replay_hidden

from .audit import audit_certificate, audit_controls
from .protocol import CAPACITY, CONTRACT, object_digest

ALPHA = Fraction(CONTRACT["alpha"])
OPTIONS = {"allow_sampling_context": True, "max_candidates": CONTRACT["max_candidates"]}


def _source_model(truth, spec, geometry, pairs, replays):
    condition = truth["condition"]
    xs = CONTRACT["origin_x"][condition]
    if ([row["x"] for row in replays] != xs or
            spec["forks"]["marginal_copies"] != CONTRACT["marginal_copies"][condition]):
        raise ValueError("source phase or fixed marginal copies differ from contract")
    if condition in {"S+", "S-", "B"}:
        counts = defaultdict(Counter)
        for origin in replays[0]["source_assignments"].values():
            counts[tuple(origin["starts"])][origin["phase"]] += 1
        labels = CONTRACT["start_layers"]
        expected_starts = {tuple(geometry["named_grid"][label]) for label in labels}
        seed_start = tuple(geometry["named_grid"]["left"])
        if set(counts) != expected_starts | {seed_start} or counts[seed_start] != {0: 1} or len(pairs) != 49:
            raise ValueError("unexpected S/B seed or cross-region molecule inventory")
        for index, label in enumerate(labels):
            table = [counts[tuple(geometry["named_grid"][label])][phase] for phase in range(4)]
            saved = truth["sampled"][label]
            if table != saved["counts"] or sum(table) != CONTRACT["molecules_per_s_layer"]:
                raise ValueError("draw inventory mismatch")
            r1, r2 = map(Fraction, CONTRACT["row_weights"][index])
            c1, c2 = map(Fraction, CONTRACT["column_weights"][index])
            marginal = (r1*c1, r1*c2, r2*c1, r2*c2)
            sense = "S+" if condition == "B" else condition
            design = CONTRACT["s_interactions"][sense][index]
            weights = [n * m * Fraction(f) for n, m, f in
                       zip((xs[0], 3-xs[0], 3-xs[0], xs[0]), marginal,
                           CONTRACT["interactions"][design], strict=True)]
            distribution = [w/sum(weights) for w in weights]
            if distribution != list(map(Fraction, saved["probabilities"])):
                raise ValueError("target sampling distribution mismatch")
            if condition == "B":
                if replays[0]["source_assignments"] != replays[1]["source_assignments"]:
                    raise ValueError("biased alias does not replay the registered source assignments")
                alias = [n * m * Fraction(f) for n, m, f in
                         zip((1, 2, 2, 1), marginal, CONTRACT["interactions"]["alias"], strict=True)]
                if [v/sum(alias) for v in alias] != distribution:
                    raise ValueError("biased alias fails full-distribution equality")
    return {row["candidate"] for row in replays}


def _literal_association(reference, spec):
    options = _literal_tables(reference)
    by_start = defaultdict(lambda: defaultdict(list))
    ambiguous, local = {}, []
    cells = list(product(*(sorted(side) for side in spec["forks"]["branches"])))
    for fragment, placements in options.items():
        if placements == {None}:
            local.append(fragment)
        elif len(placements) != 1:
            ambiguous[fragment] = [{"starts": list(starts), "cell": cells.index(cell)}
                                   for starts, cell in sorted(placements - {None})]
            if None in placements:
                ambiguous[fragment].append({"non_cross_alternative": True})
        else:
            (starts, cell), = placements
            by_start[starts][cell].append(fragment)
    tables = []
    for starts, groups in sorted(by_start.items()):
        sources = [sorted(groups[cell]) for cell in cells]
        a, b, c, d = counts = list(map(len, sources))
        rows, columns = [a+b, c+d], [a+c, b+d]
        tables.append(dict(starts=list(starts), counts=counts, fragment_ids_by_cell=sources,
                           row_margins=rows, column_margins=columns, informative=all(rows+columns)))
    return dict(cells=list(map(list, cells)), strata=tables,
                ambiguous=ambiguous, local_only_fragment_ids=sorted(local))


def _expected_soft(arm, association, reference, legal, factor, copies, calibrated_starts):
    tables = [row for row in association["strata"] if row["informative"]]
    if (arm != "D" or association["ambiguous"] or len(tables) < CONTRACT["minimum_informative_starts"]
            or any(tuple(row["starts"]) not in calibrated_starts for row in association["strata"])
            or any(reference["candidates"][key]["x"] in {0, copies} for key in legal) or len(legal) < 2):
        return {}, None, {}, False
    support, intervals, survivors = {}, {}, []
    cutoff = ALPHA / len(legal)
    near_boundary = False
    for key in sorted(legal):
        x = reference["candidates"][key]["x"]
        odds = Fraction(x, copies-x)**2
        intervals[key] = (odds / factor, odds * factor)
        nominal, lower, upper, compat = _exact_support([row["counts"] for row in tables], odds,
                                                        [factor] * len(tables))
        support[key] = {
            "nominal_odds": float(odds), "odds_intervals": [list(map(float, intervals[key])) for _ in tables],
            "nominal_conditional_table_likelihood": float(nominal), "lower_tail_upper_bound": float(lower),
            "upper_tail_upper_bound": float(upper), "compatibility_p_upper_bound": float(compat),
        }
        if compat > cutoff:
            survivors.append(key)
        near_boundary |= isclose(compat, cutoff, rel_tol=1e-12, abs_tol=1e-14)
    overlaps = [[a, b] for a, b in combinations(intervals, 2)
                if max(intervals[a][0], intervals[b][0]) <= min(intervals[a][1], intervals[b][1])]
    fields = dict(test_starts=[row["starts"] for row in tables], overlapping_odds_pairs=overlaps,
                  per_candidate_cutoff=float(cutoff), statistically_compatible=survivors)
    identified = len(survivors) == 1 and not overlaps and not near_boundary
    return support, survivors[0] if identified else None, fields, not overlaps


def _arm(arm, prediction, job, reference, spec, pairs, association, factor, certificate, sources, targets, condition):
    legal, catalog = set(reference["legal"]), set(reference["candidates"])
    result = dict(outcome="not_executed", failures=[], hard_legal=[], hard_unassessed=sorted(catalog),
                  soft_support={}, soft_unassessed=[], decision=None)
    if job["status"] != "completed":
        result.update(outcome=job["status"], reason=job.get("limit") or job.get("error"))
        return result
    if (prediction["case"] != reference["case"] or prediction["arm"] != arm or
            prediction["alpha"] != float(ALPHA) or prediction["calibration"] != certificate or
            any(prediction["sources"].get(k) != v for k, v in sources.items())):
        raise ValueError("prediction provenance does not bind to this case and calibration")
    decision = prediction["decision"]
    reported, unassessed = set(prediction["hard_legal"]), prediction["hard_unassessed"]
    common = prediction["common"]
    if common is not None and prediction["sources"]["common_receipt_sha256"] != object_digest(common):
        raise ValueError("common receipt digest mismatch")
    result.update(hard_legal=prediction["hard_legal"], hard_unassessed=unassessed,
                  soft_support=prediction["soft_support"], soft_unassessed=prediction["soft_unassessed"],
                  decision=decision)
    if decision["status"] == "resource_unresolved":
        pending = set(unassessed) if isinstance(unassessed, list) else {
            key for key, row in reference["candidates"].items()
            if unassessed["phase_parameter_x_inclusive"][0] <= row["x"] <=
            unassessed["phase_parameter_x_inclusive"][1]}
        evaluated = set() if common is None else {row["id"] for row in common["candidates"]}
        if (not pending or evaluated != catalog - pending or reported != legal & evaluated
                or decision["candidate"] is not None or prediction["soft_support"]
                or set(prediction["soft_unassessed"]) != reported):
            raise ValueError("invalid incomplete candidate inventory")
        return result | {"outcome": "resource_unresolved", "reason": decision["reason"]}
    prediction_fields(common)
    failures = result["failures"]
    if reported != legal or unassessed or len(reported) != len(prediction["hard_legal"]):
        failures.append("hard_legal_set_mismatch")
    failures.extend(_compare_arm(common, "D", grade(common, legal, catalog), reference, condition, pairs))
    actual = prediction["association"]
    if legal and any(actual[key] != association[key] for key in association):
        failures.append("literal_association_mismatch")
    calibrated_starts = {tuple(row["starts"]) for row in certificate["start_bounds"]}
    expected, choice, fields, separated = _expected_soft(
        arm, association, reference, legal, factor, spec["forks"]["marginal_copies"], calibrated_starts)
    support = prediction["soft_support"]
    if support.keys() != expected.keys():
        failures.append("soft_support_inventory_mismatch")
    else:
        for key, expected_fields in expected.items():
            if (support[key].keys() != expected_fields.keys()
                    or any((support[key][field] != value if isinstance(value, list) else
                            not isclose(support[key][field], value, rel_tol=1e-11, abs_tol=1e-14))
                           for field, value in expected_fields.items())):
                failures.append("exact_conditional_support_mismatch")
    if fields:
        overlaps = {frozenset(pair) for pair in fields["overlapping_odds_pairs"]}
        for key, got in fields.items():
            observed = actual.get(key)
            if key == "overlapping_odds_pairs":
                same = {frozenset(pair) for pair in observed} == overlaps
            elif key == "statistically_compatible":
                same = set(got) == set(observed)
            else:
                same = got == observed
            if not same:
                failures.append(f"conditional_field_mismatch:{key}")
    expected_pending = legal if len(legal) > 1 and not expected else set()
    if set(prediction["soft_unassessed"]) != expected_pending:
        failures.append("soft_unassessed_inventory_mismatch")

    status, selected = decision["status"], decision["candidate"]
    equivalent = condition in {"B", "E"}
    expected_status = ("hard_resolved" if len(legal) == 1 else
                       "statistical_preference" if choice is not None else "evidence_unresolved")
    expected_candidate = next(iter(legal)) if len(legal) == 1 else choice
    if status != expected_status or selected != expected_candidate:
        failures.append("decision_mismatch")
    if selected and equivalent:
        failures.append("equivalent_case_resolved")
    if selected is not None:
        outcome = "correct" if not equivalent and {selected} == targets else "misjudgment"
    else:
        outcome = "evidence_unresolved" if status == "evidence_unresolved" else "misjudgment"
    return result | {"outcome": "misjudgment" if failures else outcome, "odds_separated": separated,
                     "unassessed_ids": sorted(catalog - reported) if "hard_legal_set_mismatch" in failures else []}


def score_case(directory, case, family_controls, truth_path, cert_path, rates_path, jobs):
    truth = read_json(truth_path)
    spec_path = directory / f"{case}.json"
    spec = read_json(spec_path)
    condition = truth["condition"]
    geometry, control_checks = audit_controls(family_controls, spec)
    certificate = read_json(cert_path)
    factor = audit_certificate(certificate, rates_path, spec, geometry, truth["control_context"])
    sources = {
        "panel_sha256": digest(directory / "panel.json"), "case_sha256": digest(spec_path),
        "scope_sha256": certificate["scope_sha256"],
        "r1_sha256": digest(directory / "1.fq"), "r2_sha256": digest(directory / "2.fq"),
    }
    certificate["sha256"] = digest(cert_path)
    reference = evaluate(directory, case, CAPACITY, **OPTIONS)
    if truth["catalog"] != {key: row["x"] for key, row in reference["candidates"].items()}:
        raise ValueError("private frozen catalog differs from independent enumeration")
    pairs, _ = molecules(directory)
    replays = replay_hidden(directory, case, truth["construction"], CAPACITY, reference, **OPTIONS)
    targets = _source_model(truth, spec, geometry, pairs, replays)
    legal = reference["legal"]
    association = _literal_association(reference, spec)
    arms, raw = {}, {}
    for arm, (job, prediction) in jobs.items():
        try:
            raw[arm] = prediction
            arm_sources = sources if prediction is None or prediction.get("common") is not None else {
                key: value for key, value in sources.items() if key not in {"r1_sha256", "r2_sha256"}}
            arms[arm] = _arm(arm, prediction, job, reference, spec, pairs, association, factor, certificate,
                             arm_sources, targets, condition)
        except (ValueError, OSError, KeyError, TypeError, IndexError, AttributeError) as error:
            arms[arm] = dict(outcome="invalid_receipt", failures=[str(error)], hard_legal=[],
                             hard_unassessed=sorted(reference["candidates"]), soft_support={},
                             soft_unassessed=[])
    if (all(raw.get(arm) and raw[arm].get("common") is not None for arm in ("C", "D"))
            and all(arms[arm]["outcome"] != "resource_unresolved" for arm in ("C", "D"))
            and raw["C"]["common"] != raw["D"]["common"]):
        arms["D"]["failures"].append("shared_hard_evidence_mismatch")
        arms["D"]["outcome"] = "misjudgment"
    coverage = {
        key: [row["unobserved_edge_offsets"] for row in
              reference["candidates"][key]["possible_read_edge_coverage"]]
        for key in reference["candidates"]
    }
    return dict(case=case, family=truth["family"], condition=condition, catalog=truth["catalog"],
                legal=legal, origin_candidates=sorted(targets), independent_replays=replays,
                calibration_controls=control_checks, candidate_count=len(truth["catalog"]),
                informative_starts=sum(row["informative"] for row in association["strata"]),
                hard_identifiable=len(legal) == 1, unobserved_edge_offsets=coverage, association=association, arms=arms,
                transition=[arms[arm]["outcome"] for arm in ("C", "D")], work=reference["work"],
                sampled=truth["sampled"])
