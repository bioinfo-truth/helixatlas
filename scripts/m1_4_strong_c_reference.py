"""Audit #178's sealed six-case output against literal slots and exact small tables.

Run from the repository root under the budget supervisor. This scorer never
imports either predictor. It reads public construction truth only after the
anonymous model and its decision have been independently checked.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import comb, prod
from pathlib import Path

from scripts.m1_4_small_batch.joint_reference import _exact_support, _literal_tables
from scripts.m1_4_small_batch.reference import evaluate, observation
from scripts.m1_4_small_batch.scoring import _compare_arm, grade, replay_hidden

ROOT = Path("docs/m1-4-strong-c")
MANIFEST = "7bd8e1955c45df1b9b3a8aae52a9ecaff9c73460babcbdc7cabc7e1a6b93671f"
INVENTORY = "68104b5fe9b8bd686c9914baefa06cbd4eaf6be7f99e0ea0409ced1a10d93379"


def equal(actual, expected, field):
    if actual != expected:
        raise ValueError(f"{field}: expected {expected!r}, got {actual!r}")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def exact_marginal(ns, qs, observed):
    """Enumerate tuples of stratum counts directly, independently of polynomial convolution."""
    pmfs = [[comb(n, k) * q**k * (1 - q)**(n-k) for k in range(n+1)]
            for n, q in zip(ns, qs, strict=True)]
    lower = upper = Fraction(0)
    for counts in product(*(range(len(pmf)) for pmf in pmfs)):
        mass = prod(pmf[k] for k, pmf in zip(counts, pmfs, strict=True))
        if sum(counts) <= observed:
            lower += mass
        if sum(counts) >= observed:
            upper += mass
    return min(Fraction(1), 2 * min(lower, upper))


def normalize(copies, rates):
    mass = [c * w for c, w in zip(copies, rates, strict=True)]
    return tuple(Fraction(v, sum(mass)) for v in mass)


def odds(values):
    a, b, c, d = values
    return Fraction(a*d, b*c)


def margins(values):
    a, b, c, _ = values
    return a+b, a+c


def finite_overlap(xs, total, rates):
    """Both starts have the same permitted rates. A one-start equality can
    therefore be used at both starts; disjoint supports stay disjoint."""
    left, right = xs
    distributions = [[normalize((x, total-x, total-x, x), w) for w in rates] for x in (left, right)]
    projections = dict(left=lambda p: margins(p)[0], right=lambda p: margins(p)[1],
                       both_margins=margins, odds=odds, full_table=lambda p: p)
    return {name: any(fn(a) == fn(b) for a, b in product(*distributions))
            for name, fn in projections.items()}


def projected_tables(reference, spec, pairs):
    cells = list(product(*(sorted(branch) for branch in spec["forks"]["branches"])))
    bins = defaultdict(lambda: defaultdict(list))
    local = []
    projections = _literal_tables(reference)
    equal(set(projections), set(pairs), "physical molecule inventory")
    for name, choices in projections.items():
        if choices == {None}:
            local.append(name)
        else:
            # None of these six registered examples contains an ambiguous molecule.
            equal(len(choices), 1, "unique global projection")
            (start, cell), = choices
            bins[start][cell].append(name)
    strata = []
    for start, grouped in sorted(bins.items()):
        groups = [sorted(grouped[cell]) for cell in cells]
        counts = list(map(len, groups))
        a, b, c, d = counts
        rows, cols = [a+b, c+d], [a+c, b+d]
        strata.append(dict(starts=list(start), fragment_ids_by_cell=groups, counts=counts,
                           row_margins=rows, column_margins=cols, informative=all(rows+cols)))
    return dict(cells=list(map(list, cells)), local_only_fragment_ids=sorted(local),
                ambiguous={}, strata=strata)


def check_design_origins(paths, grid, regions, bounds):
    """Pairwise collision check over every possible origin, including unobserved cells."""
    origins = []
    for cell, path in enumerate(paths):
        for starts in grid:
            a, b = starts
            cross = all(p <= lo and hi <= p+150
                        for p, (lo, hi) in zip(starts, regions, strict=True))
            equal(cross, starts in bounds, "selection by calibrated start")
            origins.append(((path[a:a+150], path[b:b+150]), (starts, cell) if cross else None))
    for pair, origin in origins:
        equal({label for reads, label in origins if reads == pair}, {origin},
              "retention/projection for every hypothetical origin")


def check_candidate(x, total, tables, rates, factors, c_row, d_row, m):
    copies = (x, total-x, total-x, x)
    normalized = [normalize(copies, w) for w in rates]
    qs = list(map(margins, normalized))
    ns = list(map(sum, tables))
    choices = list(product(range(len(rates)), repeat=len(ns)))
    linked = [(i,) * len(ns) for i in range(len(rates))]
    c_cut = Fraction(1, 80*m)
    side_values = []
    evidence = {}
    for side, field in enumerate(("left", "right")):
        observed = sum(margins(table)[side] for table in tables)
        ps = {ix: exact_marginal(ns, [qs[i][side] for i in ix], observed) for ix in choices}
        side_values.append(ps)
        record = c_row[field]
        lo, hi = max(ps[ix] for ix in linked), max(ps.values())
        w = record["witness_design_index"]
        wi, ui = (w,) * len(ns), tuple(record["upper_domain_indices"])
        equal((Fraction(record["p_lower"]), Fraction(record["p_upper"])), (lo, hi), field)
        equal((ps[wi], ps[ui]), (lo, hi), field + " attaining assignments")
        equal(record["witness_rates_by_start"], [list(map(str, rates[w]))] * len(ns), field)
        for key, ix in [("q_by_start_at_witness", wi), ("q_by_start_at_upper", ui)]:
            equal(list(map(Fraction, record[key])), [qs[i][side] for i in ix], key)
        equal(lo > c_cut, True, field + " strict compatibility on frozen examples")
        equal(record["status"], "compatible", field + " decision")
        evidence[field] = [str(lo), str(hi)]
    joint = c_row["joint_witness"]
    j = joint["design_index"]
    equal(joint["rates_by_start"], [list(map(str, rates[j]))] * len(ns), "common C design")
    for side, field in enumerate(("left_p", "right_p")):
        p = side_values[side][(j,) * len(ns)]
        equal(Fraction(joint[field]), p, field)
        equal(p > c_cut, True, "simultaneous witness")
    equal(c_row["status"], "compatible", "C candidate")
    nominal = odds(copies)
    _, lower_tail, upper_tail, high = _exact_support(tables, nominal, factors)
    # Unit-width intervals return the actual two-sided p under this linked assignment.
    ps = [_exact_support(tables, odds(row), [Fraction(1)] * len(ns))[-1] for row in normalized]
    low = max(ps)
    w = d_row["witness_design_index"]
    equal((Fraction(d_row["p_lower"]), Fraction(d_row["p_upper"])), (low, high), "D bounds")
    equal(Fraction(d_row["lower_tail_upper_bound"]), lower_tail, "D lower tail bound")
    equal(Fraction(d_row["upper_tail_upper_bound"]), upper_tail, "D upper tail bound")
    equal(list(map(Fraction, d_row["witness_odds_by_start"])), [odds(normalized[w])] * len(ns),
          "D witness odds")
    equal(d_row["witness_rates_by_start"], [list(map(str, rates[w]))] * len(ns), "D rates")
    equal([tuple(map(Fraction, interval)) for interval in d_row["odds_intervals"]],
          [(nominal/f, nominal*f) for f in factors], "D outer domain")
    equal(ps[w], low, "D feasible witness")
    equal(low > Fraction(1, 40*m), True, "strict D compatibility on frozen examples")
    equal(d_row["status"], "compatible", "D candidate")
    evidence["conditional"] = [str(low), str(high)]
    return evidence


def audit_case(row, inventory, inputs):
    case = row["case"]
    directory = inputs / "anonymous" / case
    receipt = ROOT / "one-run-receipts" / (case + ".json")
    equal(digest(receipt), inventory["sha256"], "sealed case")
    recorded = load(receipt)
    ref = evaluate(directory, case, "unlimited", allow_sampling_context=True)
    spec, pairs, _, paths, _, grid = observation(directory, case, allow_sampling_context=True)
    legal = set(ref["legal"])
    m = len(legal)
    common = recorded["common"]
    common_hash = sha256(json.dumps(common, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    equal(set(recorded["hard_legal"]), legal, "complete independent hard set")
    equal(recorded["hard_unassessed"], [], "unassessed candidates")
    equal(recorded["hard_m"], m, "hard multiplicity")
    equal([Fraction(recorded[k]) for k in ("alpha_total", "c_alpha", "d_alpha")],
          [Fraction(1,20), Fraction(1,40), Fraction(1,40)], "alpha allocation")
    checks = _compare_arm(common, "D", grade(common, legal, set(ref["candidates"])), ref, None, pairs)
    equal(checks, [], "all placements, local flow, coverage, capacity and source provenance")
    projected = projected_tables(ref, spec, pairs)
    equal(recorded["association"], projected, "all molecules and starts")
    strata = projected["strata"]
    spec_total = spec["forks"]["marginal_copies"]
    xs = {key: ref["candidates"][key]["x"] for key in sorted(legal)}
    cert_path = inputs / "calibration" / (case + ".json")
    cert = load(cert_path)
    design = inputs / "calibration" / "control-design.json"
    context = spec["sampling_context"].split("/")[-1]
    equal(cert["source"], "control-design.json#" + context, "context")
    equal(cert["source_sha256"], digest(design), "public design provenance")
    equal(cert["scope_sha256"], row["scope_sha256"], "registered scope")
    equal(cert["independent_molecules_and_starts"], True, "calibration independence declaration")
    equal(recorded["calibration"], dict(cert, sha256=digest(cert_path)), "calibration receipt")
    rates = [tuple(map(Fraction, w)) for w in load(design)["interaction_rates_by_context"][context]]
    bounds = {tuple(v["starts"]): Fraction(str(v["max_interaction_odds_factor"]))
              for v in cert["start_bounds"]}
    for factor in bounds.values():
        equal(all(1/factor <= odds(w) <= factor for w in rates), True, "rate domain covered")
    check_design_origins(paths, grid, ref["regions"], bounds)
    eligible = (m > 1 and all(0 < x < spec_total for x in xs.values())
                and len(strata) == 2 and all(s["informative"] and sum(s["counts"]) >= 6 for s in strata))
    support = {}
    overlaps = None
    for arm in ("C", "D"):
        stage = recorded[arm]
        equal(stage["hard_legal"], recorded["hard_legal"], arm + " immutable inventory")
        equal(stage["common_receipt_sha256"], common_hash, arm + " common digest")
        equal(stage["statistically_evaluated"], eligible, arm + " gate on these cases")
        equal(set(stage["support"]), legal if eligible else set(), arm + " evaluated set")
        cutoff = stage["cutoff"]
        equal(Fraction(cutoff) if cutoff else None,
              (Fraction(1, (80 if arm == "C" else 40)*m) if m > 1 else None), arm + " cutoff")
    if eligible:
        overlaps = finite_overlap(xs.values(), spec_total, rates)
        comparison, = recorded["design_comparisons"]
        equal(set(comparison["candidates"]), legal, "design comparison candidates")
        equal(comparison["overlap_in_finite_outer_domain"], overlaps, "information overlap")
        equal(recorded["selection_certificate"]["valid"], True, "design-level selection gate")
        tables = [s["counts"] for s in strata]
        factors = [bounds[tuple(s["starts"])] for s in strata]
        for key, x in xs.items():
            support[x] = check_candidate(x, spec_total, tables, rates, factors,
                                         recorded["C"]["support"][key], recorded["D"]["support"][key], m)
        reasons = ("multiple_compatible_marginal_models", "multiple_compatible_conditional_models")
    elif m == 1:
        reasons = ("shared_pair_constraints",) * 2
    else:
        equal(strata, [], "unobserved association")
        reasons = ("structural_zero_outside_model",) * 2
        equal("insufficient_informative_starts_or_molecules" in recorded["C"]["reasons"],
              True, "missing support gate")
    equal(recorded["d_triggered"], eligible, "D trigger")
    selected = next(iter(legal)) if m == 1 else None
    for arm, reason in zip(("C", "D"), reasons, strict=True):
        decision = dict(status="hard_resolved" if selected else "evidence_unresolved",
                        candidate=selected, reason=reason)
        equal(recorded[arm]["decision"], decision, arm + " decision")
        equal(inventory[arm], decision, arm + " inventory")
    truth_file = inputs / "scoring" / (case + ".json")
    equal(digest(truth_file), load(ROOT / "input-manifest.json")["scoring_sha256"]["scoring/" + truth_file.name],
          "sealed public construction")
    truth = load(truth_file)
    replays = replay_hidden(directory, case, truth["construction"], "unlimited", ref,
                            allow_sampling_context=True)
    origins = sorted(replay["x"] for replay in replays)
    outcome = "unresolved" if selected is None else "correct" if origins == [xs[selected]] else "incorrect"
    return dict(label=row["label"], hard_x=sorted(xs.values()), public_origin_x=origins,
                C=outcome, D=outcome, D_triggered=eligible, reasons=reasons,
                exact_bounds_by_x=support, design_overlap=overlaps, case_sha256=inventory["sha256"])


def main():
    inputs = ROOT / "inputs"
    manifest_path = ROOT / "input-manifest.json"
    inventory_path = ROOT / "one-run-receipts" / "inventory.json"
    equal(digest(manifest_path), MANIFEST, "pre-run manifest")
    equal(digest(inventory_path), INVENTORY, "sealed inventory")
    manifest, inventory = load(manifest_path), load(inventory_path)
    for name, expected in manifest["input_sha256"].items():
        equal(digest(inputs / name), expected, name)
    cases = manifest["cases"]
    equal([r["case"] for r in inventory["cases"]], [r["case"] for r in cases], "case order")
    equal(len(cases), 6, "fixed denominator")
    rows = [audit_case(r, inv, inputs) for r, inv in zip(cases, inventory["cases"], strict=True)]
    print(json.dumps(dict(cases=rows, denominators={arm: Counter(r[arm] for r in rows)
                                                    for arm in ("C", "D")}), indent=2))


if __name__ == "__main__":
    main()
