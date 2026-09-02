"""V23 noisy placement — empirical confirmation of the mass >= 0.95 commit rule.

Materializes actual noisy reads (base errors at the Phred-implied rate) and
measures the quality-weighted soft posterior's posterior probability mass, to
confirm the two analytical predictions:

- copy-level: a fragment with R1 in the repeat and R2 straddling the junction
  with F bp of unique flank commits (top mass >= 0.95) iff F * Q >= ~13;
- coordinate-level: a unique read commits iff Q >= ~16 (the top mass is limited
  by the 1-base-shift neighbours).
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from helixatlas_path.placement_posterior import (
    decide_placement,
    quality_log_likelihood,
    soft_fragment_placement_posterior,
    soft_placement_posterior,
)

RESULT = Path("results/kmer_sphere_v23_noisy.json")
SEEDS = 5


def _major(seed: int = 7) -> tuple[str, int, int, int]:
    rng = np.random.default_rng(seed)
    bases = "ACGT"

    def rand(n: int) -> str:
        return "".join(rng.choice(list(bases), n))

    repeat = rand(300)
    major = rand(100) + repeat + rand(80) + repeat + rand(100)
    copy1_start, copy2_start = 100, 480
    copy2_end = 780
    return major, copy1_start, copy2_start, copy2_end


def materialize_noisy(read: str, error_rate: float, seed: int) -> str:
    rng = np.random.default_rng(seed)
    bases = "ACGT"
    out = []
    for b in read:
        if rng.random() < error_rate:
            out.append(rng.choice([c for c in bases if c != b]))
        else:
            out.append(b)
    return "".join(out)


def _soft_mass_two(r1, r2, sep, major, q, o1, o2) -> tuple[float, float]:
    ll1 = quality_log_likelihood(r1, major, o1, q) + quality_log_likelihood(r2, major, o1 + sep, q)
    ll2 = quality_log_likelihood(r1, major, o2, q) + quality_log_likelihood(r2, major, o2 + sep, q)
    m = max(ll1, ll2)
    e1, e2 = math.exp(ll1 - m), math.exp(ll2 - m)
    return e1 / (e1 + e2), e2 / (e1 + e2)


def _copy_level(major, copy1_start, copy2_start, copy2_end) -> list[dict]:
    copy_rel = copy2_start - copy1_start  # 380
    rows = []
    for q in (10, 12, 13, 14, 15, 16, 20, 30, 40):
        err = 10.0 ** (-q / 10.0)
        for f in (1, 5, 10, 15, 20):
            o_correct = copy2_end - 210 + f
            o_wrong = o_correct - copy_rel
            r1 = major[o_correct : o_correct + 100]
            r2 = major[copy2_end - (100 - f) : copy2_end + f]
            masses = []
            for seed in range(SEEDS):
                nr1 = materialize_noisy(r1, err, seed)
                nr2 = materialize_noisy(r2, err, seed)
                m_correct, _ = _soft_mass_two(nr1, nr2, 110, major, q, o_correct, o_wrong)
                masses.append(m_correct)
            avg_mass = float(np.mean(masses))
            rows.append(
                {
                    "Q": q,
                    "F": f,
                    "avg_top_mass": round(avg_mass, 4),
                    "commit": avg_mass >= 0.95,
                    "analytical_FxQ": f * q,
                }
            )
    return rows


def _coordinate_level() -> list[dict]:
    # a long unique major, read in the middle (two 1-base-shift neighbours)
    rng = np.random.default_rng(11)
    bases = "ACGT"
    major = "".join(rng.choice(list(bases), 1000))
    read = major[500:600]
    rows = []
    for q in (10, 12, 13, 14, 15, 16, 17, 18, 20, 30, 40):
        err = 10.0 ** (-q / 10.0)
        masses = []
        for seed in range(SEEDS):
            nread = materialize_noisy(read, err, seed)
            offsets, ms = soft_placement_posterior(nread, major, q)
            dec = decide_placement(offsets, ms)
            masses.append(dec.top_mass)
        avg_mass = float(np.mean(masses))
        rows.append({"Q": q, "avg_top_mass": round(avg_mass, 4), "commit": avg_mass >= 0.95})
    return rows


def run() -> dict:
    major, copy1_start, copy2_start, copy2_end = _major()
    payload = {
        "experiment": "v23_noisy_placement",
        "qualification_claimed": False,
        "commit_rule": "posterior probability mass >= 0.95 (Plan A)",
        "copy_level": _copy_level(major, copy1_start, copy2_start, copy2_end),
        "coordinate_level": _coordinate_level(),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = run()
    print(f"elapsed {time.perf_counter() - started:.1f}s")
    print("copy-level (F, Q -> commit):")
    for r in payload["copy_level"]:
        if r["Q"] in (10, 13, 14, 16, 20, 40):
            print(f"  Q={r['Q']:>2} F={r['F']:>2} mass={r['avg_top_mass']} commit={r['commit']}")
    print("coordinate-level (Q -> commit):")
    for r in payload["coordinate_level"]:
        print(f"  Q={r['Q']:>2} mass={r['avg_top_mass']} commit={r['commit']}")


if __name__ == "__main__":
    main()
