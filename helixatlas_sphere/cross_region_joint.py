"""Compare the existing unlimited-capacity fork solver with conditional phase inference."""

from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, exp, fsum, isclose, isfinite, log
from pathlib import Path
import sys

from . import local_path_shape
from .errors import SphereFlowError, ValidationError
from .sampling_capacity import SamplingCapacity

MAX_MOLECULES = 128
MAX_WINDOW_ASSIGNMENTS = 4096
DEFAULT_ALPHA = 0.05


def _digest(value: dict) -> str:
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def assay_scope(obs: dict, k: int) -> str:
    """Bind calibration to the public geometry and its declared sampling context."""
    forks = obs["forks"]
    return _digest({
        "k": k,
        "mate_length": local_path_shape.MATE_LENGTH,
        "segment_lengths": [len(forks[key]) for key in ("prefix", "middle", "suffix")],
        "branch_lengths": [len(branch[0]) for branch in forks["branches"]],
        "assay_starts": sorted(obs["assay_starts"]),
        "sampling_context": obs.get("sampling_context"),
        "pair_constraints": sorted({
            json.dumps(constraint, sort_keys=True) for constraint in obs["fragments"].values()
        }),
    })


def _calibration(path: Path) -> tuple[dict, dict]:
    raw = path.read_bytes()
    config = json.loads(raw)
    if (config.keys() != {"schema", "source", "source_sha256", "scope_sha256",
                         "independent_molecules_and_starts", "start_bounds"}
            or config["schema"] != "helixatlas-cross-region-calibration-v1"
            or not isinstance(config["source"], str) or not config["source"].strip()
            or any(not isinstance(digest, str) or len(digest) != 64
                   or set(digest) - set("0123456789abcdef")
                   for digest in (config["scope_sha256"], config["source_sha256"]))
            or type(config["independent_molecules_and_starts"]) is not bool):
        raise ValidationError("invalid calibration provenance or scope")
    bounds = {}
    for row in config["start_bounds"]:
        a, b = row["starts"]
        factor = row["max_interaction_odds_factor"]
        if (type(a) is not int or type(b) is not int or not 0 <= a <= b
                or (a, b) in bounds or type(factor) not in (int, float)
                or not 1 <= factor <= 10**6):
            raise ValidationError("invalid or duplicate calibration start bound")
        bounds[a, b] = factor
    return config | {"sha256": sha256(raw).hexdigest()}, bounds


def _conditional(counts: list[int], log_odds: float) -> tuple[int, list[float]]:
    ax, ay, bx, by = counts
    n, r, c = sum(counts), ax + ay, ax + bx
    low, high = max(0, r + c - n), min(r, c)
    weights = [log(comb(r, x) * comb(n - r, c - x)) + x * log_odds
               for x in range(low, high + 1)]
    shift = max(weights)
    relative = [exp(weight - shift) for weight in weights]
    total = fsum(relative)
    return low, [weight / total for weight in relative]


def _tail(strata: list[dict], parameters: list[float], *, upper: bool) -> float:
    """Convolve independent conditional distributions of AX across start strata."""
    offset, distribution = 0, [1.0]
    for row, parameter in zip(strata, parameters, strict=True):
        low, probabilities = _conditional(row["counts"], parameter)
        offset += low
        distribution = [
            fsum(distribution[i - j] * probabilities[j]
                 for j in range(max(0, i - len(distribution) + 1), min(i + 1, len(probabilities))))
            for i in range(len(distribution) + len(probabilities) - 1)
        ]
    index = sum(row["counts"][0] for row in strata) - offset
    return min(1.0, fsum(distribution[index:] if upper else distribution[:index + 1]))


def _tables(legal: list[dict], alleles: list[list[str]]) -> tuple[list[dict], dict, list[str]]:
    """Count a molecule only when all legal placements imply the same observed cell."""
    cells = {pair: i for i, pair in enumerate(product(*alleles))}
    choices = []
    for candidate in legal:
        shape = candidate["shape"]
        traces = defaultdict(set)
        for group in shape["support"]:
            cell = cells[tuple(group["ordered_alleles"])]
            for row in group["sources"]:
                traces[row["fragment_id"]].add((tuple(row["starts"]), cell))
        # A cross trace can have a non-cross alternative. Retain that possibility.
        for fragment in traces.keys() - shape["slot_options"].keys():
            traces[fragment].add(None)
        choices.append(traces)
    sources = defaultdict(lambda: [[] for _ in range(4)])
    ambiguous = {}
    all_ids = set().union(*choices)
    for fragment in sorted(all_ids):
        alternatives = set().union(*(rows.get(fragment, {None}) for rows in choices))
        if len(alternatives) != 1 or None in alternatives:
            ambiguous[fragment] = [
                {"starts": starts, "cell": cell}
                for starts, cell in sorted(alternatives - {None})
            ] + ([{"non_cross_alternative": True}] if None in alternatives else [])
        else:
            starts, cell = next(iter(alternatives))
            sources[starts][cell].append(fragment)
    tables = []
    for starts, groups in sorted(sources.items()):
        ax, ay, bx, by = counts = list(map(len, groups))
        rows, columns = [ax + ay, bx + by], [ax + bx, ay + by]
        tables.append({"starts": starts, "counts": counts, "fragment_ids_by_cell": groups,
                       "row_margins": rows, "column_margins": columns,
                       "informative": min(*rows, *columns) > 0})
    local_only = sorted({row["fragment_id"] for row in legal[0]["base"]["fragments"]} - all_ids)
    return tables, ambiguous, local_only


def _support(strata: list[dict], legal: list[dict], bounds: dict) -> tuple[dict, list[list[str]]]:
    factors = [Fraction(str(bounds[tuple(row["starts"])])) for row in strata]
    support = {}
    intervals = {}
    for candidate in legal:
        (ax, ay), (bx, by) = candidate["structure"]["phase_copies"]
        odds = Fraction(ax * by, ay * bx)
        limits = [(odds / factor, odds * factor) for factor in factors]
        intervals[candidate["id"]] = limits
        nominal = log(odds)
        lower = [log(low) for low, _ in limits]
        upper = [log(high) for _, high in limits]
        lower_tail = _tail(strata, lower, upper=False)
        upper_tail = _tail(strata, upper, upper=True)
        likelihood = 1.0
        for row in strata:
            offset, probabilities = _conditional(row["counts"], nominal)
            likelihood *= probabilities[row["counts"][0] - offset]
        support[candidate["id"]] = {
            "nominal_odds": float(odds),
            "odds_intervals": [[float(low), float(high)] for low, high in limits],
            "nominal_conditional_table_likelihood": likelihood,
            "lower_tail_upper_bound": lower_tail,
            "upper_tail_upper_bound": upper_tail,
            "compatibility_p_upper_bound": min(1.0, 2 * min(lower_tail, upper_tail)),
        }
    overlaps = [
        [left, right] for left, right in combinations(support, 2)
        if all(max(a, c) <= min(b, d) for (a, b), (c, d) in
               zip(intervals[left], intervals[right], strict=True))
    ]
    return support, overlaps


def predict(panel: Path, case_id: str, calibration: Path, *, joint: bool = False,
            alpha: float = DEFAULT_ALPHA, max_window_assignments: int = MAX_WINDOW_ASSIGNMENTS) -> dict:
    """Return the shared hard receipt plus a separate, optional statistical decision."""
    if type(alpha) not in (int, float) or not isfinite(alpha) or not 0 < alpha < 1:
        raise ValidationError("alpha must be between zero and one")
    obs, k, catalog_budget = local_path_shape._inputs(panel, case_id)
    if "forks" not in obs:
        raise ValidationError("cross-region phase inference requires the registered fork assay")
    copies = obs["forks"]["marginal_copies"]
    count, _, _ = local_path_shape._catalog(obs, k, 0)
    calibrator, bounds = _calibration(calibration)
    scope = assay_scope(obs, k)
    common_source = {
        "scope_sha256": scope,
        "panel_sha256": sha256(panel.read_bytes()).hexdigest(),
        "case_sha256": sha256(panel.with_name(f"{case_id}.json").read_bytes()).hexdigest(),
    }
    result = {
        "case": case_id, "arm": "D" if joint else "C", "alpha": alpha,
        "calibration": calibrator, "sources": common_source,
        "hard_legal": [], "hard_unassessed": [], "soft_unassessed": [],
        "common": None, "association": {}, "soft_support": {},
        "decision": {"status": "evidence_unresolved", "candidate": None, "reason": None},
    }
    decision = result["decision"]
    if count > catalog_budget or len(obs["fragments"]) > MAX_MOLECULES:
        result["hard_unassessed"] = {"phase_parameter_x_inclusive": [0, copies]}
        decision.update(status="resource_unresolved",
                        reason="candidate_budget" if count > catalog_budget else "molecule_budget")
        return result

    common = local_path_shape.predict(
        panel, case_id, morphology=True, sampling_capacity=SamplingCapacity.UNLIMITED,
        max_window_assignments=max_window_assignments,
    )
    for key in ("r1", "r2"):
        common_source[f"{key}_sha256"] = sha256(panel.with_name(obs[key]).read_bytes()).hexdigest()
    common_source["common_receipt_sha256"] = _digest(common)
    result.update(common=common, hard_legal=common["retained"], hard_unassessed=common.get("unassessed", []))
    if common["status"] == "resource_unresolved":
        result["soft_unassessed"] = common["retained"]
        decision.update(status="resource_unresolved", reason=common["limit"])
        return result
    legal = [candidate for candidate in common["candidates"] if not candidate["exclusions"]]
    if not legal:
        decision.update(status="conflict", reason="no_hard_legal_candidate")
        return result
    alleles = [sorted(side) for side in obs["forks"]["branches"]]
    tables, ambiguous, local_only = _tables(legal, alleles)
    result["association"] = {
        "cells": list(product(*alleles)), "strata": tables, "ambiguous": ambiguous,
        "local_only_fragment_ids": local_only,
    }
    if len(legal) == 1:
        decision.update(status="hard_resolved", candidate=legal[0]["id"], reason="shared_pair_constraints")
        return result

    strata = [row for row in tables if row["informative"]]
    context = obs.get("sampling_context")
    if ambiguous:
        reason = "ambiguous_cross_region_placement"
    elif len(strata) < 2:
        reason = "insufficient_informative_starts"
    elif (not isinstance(context, str) or not context.strip() or scope != calibrator["scope_sha256"]
          or not calibrator["independent_molecules_and_starts"]
          or any(tuple(row["starts"]) not in bounds for row in tables)):
        reason = "calibration_not_applicable"
    elif any(0 in sum(candidate["structure"]["phase_copies"], []) for candidate in legal):
        reason = "structural_zero_outside_model"
    elif not joint:
        reason = "shared_constraints_and_margins_tied"
    else:
        support, overlaps = _support(strata, legal, bounds)
        cutoff = alpha / len(legal)
        survivors = [candidate for candidate, row in support.items()
                     if row["compatibility_p_upper_bound"] > cutoff]
        result["soft_support"] = support
        result["association"].update(
            test_starts=[row["starts"] for row in strata], overlapping_odds_pairs=overlaps,
            per_candidate_cutoff=cutoff, statistically_compatible=survivors,
        )
        if overlaps:
            reason = "calibrated_odds_overlap"
        elif any(isclose(row["compatibility_p_upper_bound"], cutoff, rel_tol=1e-12, abs_tol=1e-14)
                 for row in support.values()):
            reason = "compatibility_threshold_boundary"
        elif len(survivors) == 1:
            decision.update(status="statistical_preference", candidate=survivors[0],
                            reason="unique_compatible_conditional_distribution")
            return result
        else:
            reason = "multiple_compatible_models" if survivors else "no_compatible_model"

    if not result["soft_support"]:
        result["soft_unassessed"] = common["retained"]
    decision["reason"] = reason
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("case")
    parser.add_argument("calibration", type=Path)
    parser.add_argument("--joint", action="store_true")
    parser.add_argument("--alpha", type=float, default=DEFAULT_ALPHA)
    parser.add_argument("--max-window-assignments", type=int, default=MAX_WINDOW_ASSIGNMENTS)
    args = parser.parse_args()
    try:
        report = predict(args.panel, args.case, args.calibration, joint=args.joint,
                         alpha=args.alpha, max_window_assignments=args.max_window_assignments)
    except (SphereFlowError, ValueError, OSError, EOFError, KeyError, TypeError, OverflowError) as error:
        parser.error(str(error))
    json.dump(report, sys.stdout, separators=(",", ":"), allow_nan=False)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
