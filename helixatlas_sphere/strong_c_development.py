"""Issue 178: one fixed public development comparison, not a formal predictor.

Read only the hash-bound anonymous inputs and public designs. The common
receipt comes from the existing unlimited-capacity implementation. Every
statistical calculation is rational; no inference uses the scoring directory.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb
import os
from pathlib import Path
import time

from . import cross_region_joint as joint, local_path_shape as local

MANIFEST_SHA256 = "7bd8e1955c45df1b9b3a8aae52a9ecaff9c73460babcbdc7cabc7e1a6b93671f"
DOMAIN = "issue-169-public-development-v1"
STAGE_ALPHA = Fraction(1, 40)
ONE = Fraction(1)
MATE = local.MATE_LENGTH


def read_json(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def convolve(first, second):
    """Polynomial multiplication with exact coefficients, represented by lists."""
    out = [Fraction(0)] * (len(first) + len(second) - 1)
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            out[i + j] += a * b
    return out


def two_tails(distribution, observed):
    if not 0 <= observed < len(distribution) or sum(distribution) != ONE:
        raise ValueError("invalid exact probability distribution or observation")
    return sum(distribution[:observed + 1]), sum(distribution[observed:])


def double_tail(tails):
    return min(ONE, 2 * min(tails))


def probabilities(copies, rates):
    masses = [count * rate for count, rate in zip(copies, rates, strict=True)]
    total = sum(masses)
    if total <= 0 or any(mass <= 0 for mass in masses):
        raise ValueError("four strictly positive masses required for soft inference")
    return tuple(mass / total for mass in masses)


def margins(prob):
    return prob[0] + prob[1], prob[0] + prob[2]


def odds(prob):
    return prob[0] * prob[3] / (prob[1] * prob[2])


def binomial_sum(tables, q, side):
    distribution = [ONE]
    observed = 0
    for row, parameter in zip(tables, q, strict=True):
        n = sum(row["counts"])
        if not 0 <= parameter <= 1:
            raise ValueError("invalid marginal probability")
        observed += row["row_margins" if side == 0 else "column_margins"][0]
        distribution = convolve(distribution, [
            comb(n, i) * parameter**i * (1 - parameter)**(n - i)
            for i in range(n + 1)
        ])
    return double_tail(two_tails(distribution, observed))


def conditional_tails(tables, theta):
    distribution = [ONE]
    offset = observed = 0
    for row, parameter in zip(tables, theta, strict=True):
        n, r, c = sum(row["counts"]), row["row_margins"][0], row["column_margins"][0]
        if parameter <= 0:
            raise ValueError("invalid odds")
        lo, hi = max(0, r + c - n), min(r, c)
        weights = [comb(r, x) * comb(n - r, c - x) * parameter**x
                   for x in range(lo, hi + 1)]
        total = sum(weights)
        distribution = convolve(distribution, [weight / total for weight in weights])
        offset += lo
        observed += row["counts"][0]
    return two_tails(distribution, observed - offset)


def classification(lower, upper, cutoff):
    if not 0 <= lower <= upper <= 1:
        raise ValueError("invalid guaranteed bounds")
    if upper < cutoff:
        return "rejected"
    if lower > cutoff:
        return "compatible"
    if upper == cutoff or lower == cutoff:
        return "critical"
    return "not_rejected"


def bound_record(lower, upper, cutoff, design, witness, **extra):
    return {
        "p_lower": lower,
        "p_upper": upper,
        "status": classification(lower, upper, cutoff),
        "witness_design_index": design,
        "witness_rates_by_start": witness,
        **extra,
    }


def phase_copies(candidate):
    return tuple(value for side in candidate["structure"]["phase_copies"] for value in side)


def selection_certificate(obs, calibrated_starts):
    """Prove the counting filter is constant within each declared design stratum.

    Compare oriented mate literals for all hypothetical origin cells and all
    registered starts against every possible path/placement, even hard-excluded
    paths. FR at the second mate means its path-oriented literal is the reverse
    complement of the sequenced mate. No observed frequency is used.
    """
    forks = obs["forks"]
    left, right = (sorted(pair) for pair in forks["branches"])
    start_left = len(forks["prefix"])
    end_left = start_left + len(left[0])
    start_right = end_left + len(forks["middle"])
    end_right = start_right + len(right[0])
    regions = [(start_left, end_left), (start_right, end_right)]
    paths = [forks["prefix"] + a + forks["middle"] + b + forks["suffix"]
             for a, b in product(left, right)]
    layout = sorted(map(tuple, obs["assay_starts"]))
    constraints = {json.dumps(row, sort_keys=True) for row in obs["fragments"].values()}
    if len(constraints) != 1:
        return {"valid": False, "reason": "varying_pair_constraints"}
    constraint = json.loads(next(iter(constraints)))
    if constraint["orientation"] != "FR":
        return {"valid": False, "reason": "non_FR_design"}

    def cross(starts):
        return all(p <= lo and hi <= p + MATE
                   for p, (lo, hi) in zip(starts, regions, strict=True))

    cross_starts = [starts for starts in layout if cross(starts)]
    if sorted(calibrated_starts) != cross_starts or len(cross_starts) != 2:
        return {"valid": False, "reason": "cross_start_calibration_mismatch"}

    def legal(starts):
        a, b = starts
        span = b - a + MATE
        return a <= b and all(bounds is None or bounds[0] <= span <= bounds[1]
                              for bounds in (constraint["library_span_bp"],
                                             constraint["observed_span_bp"]))

    def mate_literals(path, starts):
        return tuple(path[p:p + MATE] for p in starts)

    options = {}
    for cell, path in enumerate(paths):
        for starts in layout:
            if not legal(starts):
                return {"valid": False, "reason": "registered_start_not_pair_legal"}
            observation = mate_literals(path, starts)
            options.setdefault(observation, set()).add((starts, cell) if cross(starts) else None)
    for cell, path in enumerate(paths):
        for starts in layout:
            expected = {(starts, cell)} if cross(starts) else {None}
            if options[mate_literals(path, starts)] != expected:
                return {"valid": False, "reason": "design_level_selection_ambiguity",
                        "origin_start": starts, "origin_cell": cell}
    return {"valid": True, "reason": "all_design_origins_preserve_cross_selection",
            "origins_checked": len(paths) * len(layout),
            "cross_origins_checked": len(paths) * len(cross_starts),
            "cross_starts": cross_starts,
            "unique_literal_pairs": len(options)}


def calibration_domain(obs, k, certificate, bounds, design_path, tables):
    design = read_json(design_path)
    context = obs.get("sampling_context", "")
    if not isinstance(context, str) or not context.startswith(DOMAIN + "/"):
        raise ValueError("unexpected public design context")
    suffix = context.removeprefix(DOMAIN + "/")
    if (certificate["scope_sha256"] != joint.assay_scope(obs, k)
            or certificate["source"] != "control-design.json#" + suffix
            or certificate["source_sha256"] != digest(design_path)
            or not certificate["independent_molecules_and_starts"]
            or suffix not in design["interaction_rates_by_context"]
            or len(bounds) != 2 or not all(tuple(row["starts"]) in bounds for row in tables)):
        raise ValueError("calibration source, scope, independence or starts mismatch")
    rates = tuple(tuple(map(Fraction, vector))
                  for vector in design["interaction_rates_by_context"][suffix])
    if not rates or any(len(vector) != 4 or min(vector) <= 0 for vector in rates):
        raise ValueError("empty or invalid public rate domain")
    for factor in bounds.values():
        factor = Fraction(str(factor))
        if any(not 1 / factor <= odds(vector) <= factor for vector in rates):
            raise ValueError("public rate vector outside calibrated odds domain")
    return rates


def strong_c(legal, tables, rates, cutoff):
    """Enumerate the complete finite outer rate domain and joint-design witnesses."""
    sides = ("left", "right")
    combinations_by_start = list(product(range(len(rates)), repeat=len(tables)))
    witness_indices = [tuple([i] * len(tables)) for i in range(len(rates))]
    reports, design_supports = {}, {}
    for candidate in legal:
        key, copies = candidate["id"], phase_copies(candidate)
        by_rate = [probabilities(copies, vector) for vector in rates]
        p_values = {indices: tuple(
            binomial_sum(tables, [margins(by_rate[i])[side] for i in indices], side)
            for side in (0, 1)
        ) for indices in combinations_by_start}
        result = {}
        for side, name in enumerate(sides):
            maximizer = max(combinations_by_start, key=lambda ix: p_values[ix][side])
            witness = max(witness_indices, key=lambda ix: p_values[ix][side])
            result[name] = bound_record(
                p_values[witness][side], p_values[maximizer][side], cutoff,
                witness[0], [rates[i] for i in witness],
                upper_domain_indices=maximizer,
                q_by_start_at_witness=[margins(by_rate[i])[side] for i in witness],
                q_by_start_at_upper=[margins(by_rate[i])[side] for i in maximizer],
                exact_outer_domain=True,
            )
        both = [indices for indices in witness_indices
                if all(p > cutoff for p in p_values[indices])]
        result["joint_witness"] = None if not both else {
            "design_index": both[0][0], "rates_by_start": [rates[i] for i in both[0]],
            "left_p": p_values[both[0]][0], "right_p": p_values[both[0]][1],
        }
        states = {result[name]["status"] for name in sides}
        if "rejected" in states:
            result["status"] = "rejected"
        elif states == {"compatible"} and both:
            result["status"] = "compatible"
        elif states == {"compatible"}:
            result["status"] = "joint_witness_missing"
        elif "critical" in states:
            result["status"] = "critical"
        else:
            result["status"] = "not_rejected"
        reports[key] = result
        # Descriptive design support only. Do not use joint margins/odds to
        # combine the sides or to change a C decision.
        design_supports[key] = {
            "left": {tuple(margins(by_rate[i])[0] for i in ix) for ix in combinations_by_start},
            "right": {tuple(margins(by_rate[i])[1] for i in ix) for ix in combinations_by_start},
            "both_margins": {tuple(margins(by_rate[i]) for i in ix) for ix in combinations_by_start},
            "odds": {tuple(odds(by_rate[i]) for i in ix) for ix in combinations_by_start},
            "full_table": {tuple(by_rate[i] for i in ix) for ix in combinations_by_start},
        }
    design_comparisons = [{
        "candidates": [a, b],
        "overlap_in_finite_outer_domain": {
            kind: bool(values & design_supports[b][kind])
            for kind, values in design_supports[a].items()
        },
    } for a, b in combinations(design_supports, 2)]
    return reports, design_comparisons


def association_d(legal, tables, rates, bounds, cutoff):
    reports = {}
    for candidate in legal:
        copies = phase_copies(candidate)
        nominal = Fraction(copies[0] * copies[3], copies[1] * copies[2])
        factors = [Fraction(str(bounds[tuple(row["starts"])])) for row in tables]
        lower_theta = [nominal / factor for factor in factors]
        upper_theta = [nominal * factor for factor in factors]
        # Stochastic monotonicity of each noncentral hypergeometric layer
        # makes these valid tail bounds even for a linked joint parameter.
        lower_tail_upper = conditional_tails(tables, lower_theta)[0]
        upper_tail_upper = conditional_tails(tables, upper_theta)[1]
        upper = double_tail((lower_tail_upper, upper_tail_upper))
        theta = [odds(probabilities(copies, vector)) for vector in rates]
        witness_p = [double_tail(conditional_tails(tables, [value] * len(tables)))
                     for value in theta]
        witness = max(range(len(rates)), key=witness_p.__getitem__)
        reports[candidate["id"]] = bound_record(
            witness_p[witness], upper, cutoff, witness, [rates[witness]] * len(tables),
            nominal_odds=nominal, odds_intervals=list(zip(lower_theta, upper_theta)),
            lower_tail_upper_bound=lower_tail_upper, upper_tail_upper_bound=upper_tail_upper,
            witness_odds_by_start=[theta[witness]] * len(tables),
        )
    return reports


def decision(status, reason, candidate=None):
    return {"status": status, "reason": reason, "candidate": candidate}


def decide_c(support):
    """Return decision, all anomaly causes and whether D may be attempted."""
    compatible = [key for key, row in support.items() if row["status"] == "compatible"]
    side_sets = [{key for key, row in support.items() if row[side]["status"] == "compatible"}
                 for side in ("left", "right")]
    reasons = []
    side_states = {row[side]["status"] for row in support.values() for side in ("left", "right")}
    if side_sets[0] and side_sets[1] and not side_sets[0] & side_sets[1]:
        reasons.append("side_conflict")
    if "critical" in side_states:
        reasons.append("threshold_boundary")
    if "not_rejected" in side_states:
        reasons.append("not_rejected_without_witness")
    if any(row["status"] == "joint_witness_missing" for row in support.values()):
        reasons.append("no_joint_calibration_witness")
    if not compatible:
        reasons.append("zero_certified_compatible_candidates")
    if reasons:
        return decision("evidence_unresolved", reasons[0]), reasons, False
    if len(compatible) == 1 and all(row["status"] in {"compatible", "rejected"}
                                    for row in support.values()):
        return decision("statistical_preference", "unique_two_side_compatible", compatible[0]), [], False
    if len(compatible) > 1 and all(row["status"] in {"compatible", "rejected"}
                                  for row in support.values()):
        return decision("evidence_unresolved", "multiple_compatible_marginal_models"), [], True
    return decision("evidence_unresolved", "incomplete_marginal_classification"), [
        "incomplete_marginal_classification"], False


def decide_d(support, c_support):
    compatible = [key for key, row in support.items() if row["status"] == "compatible"]
    states = {row["status"] for row in support.values()}
    reasons = []
    if "critical" in states:
        reasons.append("threshold_boundary")
    if "not_rejected" in states:
        reasons.append("not_rejected_without_witness")
    if not compatible:
        reasons.append("zero_certified_compatible_candidates")
    if len(compatible) == 1 and c_support[compatible[0]]["status"] != "compatible":
        reasons.append("cross_stage_conflict")
    if reasons:
        return decision("evidence_unresolved", reasons[0]), reasons
    if len(compatible) == 1 and states <= {"compatible", "rejected"}:
        return decision("statistical_preference", "unique_compatible_conditional_model", compatible[0]), []
    return decision("evidence_unresolved", "multiple_compatible_conditional_models"), []


def stage(base_decision, *, cutoff=None, support=None, evaluated=False, reasons=None, wall_s=None):
    return {
        "decision": base_decision, "cutoff": cutoff, "support": support or {},
        "statistically_evaluated": evaluated, "reasons": reasons or [], "wall_s": wall_s,
    }


def finish(result):
    """Bind each arm to the exact same complete (or partial) hard receipt."""
    hard = result["hard_legal"]
    receipt = result["sources"].get("common_receipt_sha256")
    if result["common"] is not None and receipt != joint._digest(result["common"]):
        raise ValueError("shared common receipt changed")
    for arm in ("C", "D"):
        result[arm].update(hard_legal=list(hard), common_receipt_sha256=receipt)
        if (result[arm]["statistically_evaluated"]
                and set(result[arm]["support"]) != set(hard)):
            raise ValueError("statistical stage changed hard inventory")
        if (result[arm]["decision"]["candidate"] is not None
                and result[arm]["decision"]["candidate"] not in hard):
            raise ValueError("decision outside common hard inventory")
    return result


def predict_case(panel, case, calibration, design_path):
    """Use one unchanged common receipt and then the frozen two-stage rule."""
    common_start = time.monotonic()
    shared = joint.predict(panel, case, calibration, joint=False)
    common_elapsed = time.monotonic() - common_start
    hard = shared["hard_legal"]
    m = len(hard)
    result = {key: shared[key] for key in (
        "case", "calibration", "sources", "common", "hard_legal", "hard_unassessed", "association")}
    result.update(schema="helixatlas-178-public-development-v1", hard_m=m,
                  alpha_total=2 * STAGE_ALPHA, c_alpha=STAGE_ALPHA, d_alpha=STAGE_ALPHA,
                  common_wall_s=common_elapsed, d_triggered=False)
    if shared["decision"]["status"] in {"hard_resolved", "resource_unresolved", "conflict"}:
        original = shared["decision"].copy()
        result["C"] = stage(original, reasons=[original["reason"]])
        result["D"] = stage(original.copy(), reasons=["inherits_common_hard_result"])
        return finish(result)
    common = shared["common"]
    legal = [candidate for candidate in common["candidates"] if not candidate["exclusions"]]
    if set(hard) != {candidate["id"] for candidate in legal} or m < 2:
        raise ValueError("common hard candidate inventory inconsistent")
    association = shared["association"]
    tables = association["strata"]
    c_cutoff, d_cutoff = STAGE_ALPHA / (2 * m), STAGE_ALPHA / m
    c_start = time.monotonic()
    obs, k, _ = local._inputs(panel, case)
    certificate, bounds = joint._calibration(calibration)
    reasons = []
    if association["ambiguous"]:
        reasons.append("ambiguous_cross_region_placement")
    if any(row["quality"] != "I" * MATE for row in common["raw_reads"]):
        reasons.append("quality_outside_exact_public_assay")
    if any(0 in phase_copies(candidate) for candidate in legal):
        reasons.append("structural_zero_outside_model")
    if (len(tables) != 2 or any(sum(row["counts"]) < 6 or not row["informative"] for row in tables)
            or {tuple(row["starts"]) for row in tables} != bounds.keys()):
        reasons.append("insufficient_informative_starts_or_molecules")

    try:
        rates = calibration_domain(obs, k, certificate, bounds, design_path, tables)
    except (ValueError, KeyError, TypeError) as error:
        reasons.append("calibration_not_applicable")
        result["calibration_error"] = str(error)
    proof = selection_certificate(obs, bounds)
    result["selection_certificate"] = proof
    if not proof["valid"]:
        reasons.append(proof["reason"])
    counted = [f for row in tables for group in row["fragment_ids_by_cell"] for f in group]
    partition = counted + list(association["ambiguous"]) + association["local_only_fragment_ids"]
    if len(partition) != len(set(partition)) or set(partition) != set(obs["fragments"]):
        reasons.append("physical_id_partition_inconsistent")

    if reasons:
        unresolved = decision("evidence_unresolved", reasons[0])
        result["C"] = stage(unresolved, cutoff=c_cutoff, reasons=reasons,
                            wall_s=time.monotonic() - c_start)
        result["D"] = stage(unresolved.copy(), cutoff=d_cutoff, reasons=["blocked_by_common_gate"])
        return finish(result)

    result["rate_domain"] = {"ordered_rates": rates, "outer_joint_size": len(rates)**len(tables),
                             "witness_binding": "same_public_design_vector_at_every_start",
                             "starts": [row["starts"] for row in tables]}
    c_support, design_comparisons = strong_c(legal, tables, rates, c_cutoff)
    c_decision, reasons, trigger = decide_c(c_support)
    result["design_comparisons"] = design_comparisons
    result["C"] = stage(c_decision, cutoff=c_cutoff, support=c_support, evaluated=True,
                        reasons=reasons, wall_s=time.monotonic() - c_start)
    result["d_triggered"] = trigger
    if not trigger:
        result["D"] = stage(c_decision.copy(), cutoff=d_cutoff,
                            reasons=["inherits_C" if c_decision["candidate"] is not None
                                     else "blocked_by_C_abnormal_unresolved"])
        return finish(result)

    d_start = time.monotonic()
    d_support = association_d(legal, tables, rates, bounds, d_cutoff)
    if set(d_support) != set(c_support) or set(d_support) != set(hard):
        raise ValueError("D must evaluate complete unchanged hard set")
    d_decision, d_reasons = decide_d(d_support, c_support)
    result["D"] = stage(d_decision, cutoff=d_cutoff, support=d_support, evaluated=True,
                        reasons=d_reasons, wall_s=time.monotonic() - d_start)
    return finish(result)


def json_default(value):
    if isinstance(value, Fraction):
        return str(value)
    raise TypeError(f"cannot serialize {type(value)}")


def write_record(path, record):
    with path.open("x", encoding="utf-8") as file:
        json.dump(record, file, default=json_default, sort_keys=True, allow_nan=False, indent=2)
        file.write("\n")


def run(manifest_path, output):
    if digest(manifest_path) != MANIFEST_SHA256:
        raise ValueError("not the originally committed freeze manifest")
    manifest = read_json(manifest_path)
    repo = Path(__file__).resolve().parents[1]
    if not output.resolve().is_relative_to(repo):
        raise ValueError("use a new output directory inside the task worktree")
    root = manifest_path.parent / "inputs"
    for filename, expected in manifest["source_sha256"].items():
        if digest(repo / filename) != expected:
            raise ValueError(f"frozen source changed: {filename}")
    for filename, expected in manifest["input_sha256"].items():
        if digest(root / filename) != expected:
            raise ValueError(f"frozen public input changed: {filename}")
    output.mkdir()
    inventory = []
    stopped = False
    for row in manifest["cases"]:
        case = row["case"]
        if stopped:
            inventory.append({"case": case, "status": "unassessed_after_resource_stop"})
            continue
        result = predict_case(root / "anonymous" / case / "panel.json", case,
                              root / "calibration" / f"{case}.json",
                              root / "calibration" / "control-design.json")
        path = output / f"{case}.json"
        write_record(path, result)
        inventory.append({"case": case, "status": "receipt_written", "sha256": digest(path),
                          "C": result["C"]["decision"], "D": result["D"]["decision"]})
        stopped = result["C"]["decision"]["status"] == "resource_unresolved"
        print(json.dumps(inventory[-1], sort_keys=True), flush=True)
    write_record(output / "inventory.json", {
        "manifest_sha256": MANIFEST_SHA256, "planned_cases": len(manifest["cases"]),
        "cases": inventory, "resource_stop": stopped,
    })
    return 124 if stopped else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    # Fail closed on a naked CLI invocation; the resource guard and shared
    # ledger additionally enforce stage and cumulative deadlines.
    member = Path("/proc/self/cgroup").read_text().strip()
    if not member.startswith("0::/") or "\n" in member:
        parser.error("requires unified cgroup v2 and the resource guard")
    group = Path("/sys/fs/cgroup") / member.removeprefix("0::/")
    quota, period = (group / "cpu.max").read_text().split()
    if (quota == "max" or int(quota) > int(period) or len(os.sched_getaffinity(0)) != 1
            or (group / "memory.max").read_text().strip() != str(1 << 30)
            or (group / "memory.swap.max").read_text().strip() != "0"
            or (group / "memory.oom.group").read_text().strip() != "1"):
        parser.error("requires the 1 CPU / 1 GiB whole-tree resource guard")
    raise SystemExit(run(args.manifest, args.output))


if __name__ == "__main__":
    main()
