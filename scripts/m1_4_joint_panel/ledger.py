"""Whole-panel denominator, transfer and interpretation accounting."""

from collections import Counter, defaultdict
from statistics import median

from .protocol import CONDITIONS, CONTRACT, TARGET_CASES


def summarize(rows, repeats, prediction_count, score_count, stop):
    if len(rows) != TARGET_CASES:
        raise ValueError("ledger must retain every planned case")
    strata = defaultdict(list)
    for row in rows:
        strata[row["condition"]].append(row)
    transitions = Counter("→".join(row["transition"]) for row in rows)
    per_arm = {arm: Counter(row["arms"][arm]["outcome"] for row in rows) for arm in ("C", "D")}
    s_rows = strata["S+"] + strata["S-"]
    gains = {r["family"] for r in s_rows if r["transition"][0] != "correct" and
             r["transition"][1] == "correct"}
    net = sum(int(r["transition"][1] == "correct") - int(r["transition"][0] == "correct") for r in s_rows)
    new_misjudgment = sum(r["transition"][1] == "misjudgment" and r["transition"][0] != "misjudgment"
                          for r in rows)
    gates = {
        "s_families": len(gains) >= CONTRACT["minimum_s_families"],
        "s_net_correct": net >= CONTRACT["minimum_s_net_correct"],
        "no_new_misjudgment": new_misjudgment == 0,
        "equivalents_unresolved": all(row["transition"] == ["evidence_unresolved"]*2
                                      for row in strata["B"] + strata["E"]),
        "geometry_correct": all(row["transition"] == ["correct"]*2 for row in strata["G"]),
    }
    complete = {"correct", "misjudgment", "evidence_unresolved"}
    quality = {r["case"]: r for r in rows if r["transition"][0] == r["transition"][1]
               and r["transition"][0] in complete and
               r["arms"]["C"]["hard_legal"] == r["arms"]["D"]["hard_legal"] and
               not any(r["arms"][arm].get("failures") for arm in ("C", "D"))}
    pairs = [row for row in repeats if row["case"] in quality and row.get("matched_functional_receipts")]
    scope_ok = (set(complete).issuperset(outcome for arm in per_arm.values() for outcome in arm)
                and not stop and any(r["arms"]["D"].get("odds_separated") for r in s_rows)
                and any(r["transition"][0] == "evidence_unresolved" for r in s_rows))
    if not prediction_count:
        conclusion = "not_run"
    elif not scope_ok:
        conclusion = "evidence_insufficient"
    else:
        conclusion = "mechanism_threshold_met" if all(gates.values()) else "run_below_threshold"
    decisions = {arm: sum((row["arms"][arm].get("decision") or {}).get("candidate") is not None
                          for row in rows) for arm in per_arm}
    return {
        "conclusion": conclusion, "stop": stop, "planned_cases": TARGET_CASES, "conditions": {
            condition: {"denominator": len(strata[condition]), "transitions": dict(Counter(
                "→".join(row["transition"]) for row in strata[condition]))} for condition in CONDITIONS},
        "families": {family: {"denominator": 5, "correct_gain_in_s": family in gains}
                     for family in sorted({r["family"] for r in rows})},
        "s_denominator": len(s_rows), "s_families_with_gain": len(gains), "s_correct_net_gain": net,
        "new_misjudgments": new_misjudgment, "gates": gates,
        "decision_coverage": {arm: {"decisions": decisions[arm],
                            "denominator": TARGET_CASES}
                              for arm in per_arm},
        "outcomes": {arm: dict(values) for arm, values in per_arm.items()}, "transitions": dict(transitions),
        "prediction_jobs": prediction_count, "score_jobs": score_count, "same_quality_resource_pairs": pairs,
        "median_d_over_c_wall": median(pair["wall_ns"]["D"] / pair["wall_ns"]["C"] for pair in pairs)
        if pairs else None,
        "median_d_over_c_peak": median(pair["memory_peak_bytes"]["D"] / pair["memory_peak_bytes"]["C"]
                                       for pair in pairs) if pairs else None,
        "cases": rows,
    }
