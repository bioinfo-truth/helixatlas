"""Production qualification — P2 factor-graph overlay (revealed development).

Applies the abundance factor graph (Binomial-Poisson posterior) to the P1
material's flow counts, and checks the frozen gates
(docs/production-qualification-p2-factor-graph-preregistration.md).

``qualification_claimed`` is ``False`` — P2 is the soft overlay, not the
qualification (that is P4).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from helixatlas_path.factor_graph import abundance_factor_graph, decide, decide_K2

RESULT = Path("results/kmer_sphere_production_p2_factor_graph.json")
MATERIAL = Path("results/kmer_sphere_production_p1_material.json")
COMMIT_MASS = 0.95


def run() -> dict:
    material = json.loads(MATERIAL.read_text())
    n_A = material["a_unique_kmer_count"]
    n_B = material["b_unique_kmer_count"]

    arms = {}
    for name, arm in material["arms"].items():
        # per-seed: rank the hypotheses; K=2 signal = posterior mass on r != 1
        per_seed = []
        r_top_counts: dict[str, int] = {}
        k2_masses = []
        for row in arm["per_seed"]:
            hyps = abundance_factor_graph(row["flow_a"], row["flow_b"], n_A, n_B)
            top, _ = decide(hyps, COMMIT_MASS)
            k2m, committed_K2 = decide_K2(hyps, COMMIT_MASS)
            k2_masses.append(k2m)
            per_seed.append(
                {
                    "seed": row["seed"],
                    "top_r": top.r,
                    "k2_mass": round(k2m, 6),
                    "committed_K2": committed_K2,
                    "masses": {h.r: round(h.mass, 4) for h in hyps},
                }
            )
            r_top_counts[top.r] = r_top_counts.get(top.r, 0) + 1
        majority_r = max(r_top_counts, key=r_top_counts.get)
        arms[name] = {
            "expected_ratio": arm["expected_ratio"],
            "avg_k2_mass": round(float(np.mean(k2_masses)), 6),
            "majority_top_r": majority_r,
            "committed_K2_any_seed": any(s["committed_K2"] for s in per_seed),
            "per_seed": per_seed,
        }

    r1 = arms["r1"]
    r3 = arms["r3"]
    # G1 normalization: one seed's masses sum to 1
    sample_masses = r1["per_seed"][0]["masses"]
    checks = {
        "G1_posterior_normalized": abs(sum(sample_masses.values()) - 1.0) < 1e-9,
        "G2_r1_abstains_on_K2": r1["avg_k2_mass"] < COMMIT_MASS,
        "G3_r3_commits_K2": r3["avg_k2_mass"] >= COMMIT_MASS and r3["majority_top_r"] != 1.0,
        "G4_k2_signal_increases_with_r": r3["avg_k2_mass"] > r1["avg_k2_mass"],
    }
    payload = {
        "experiment": "production_p2_factor_graph",
        "qualification_claimed": False,
        "commit_mass": COMMIT_MASS,
        "arms": arms,
        "checks": checks,
        "passed": all(checks.values()),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
