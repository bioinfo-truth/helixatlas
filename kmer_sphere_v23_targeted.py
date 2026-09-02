"""V23 targeted tests A/B/C (frozen spec: docs/v23-targeted-tests-spec.md).

A — noisy/quality placement: copy-level Bayes factor vs flank exposure F and
    Phred Q, and where Bayes-factor vs mass-fraction commit rules diverge.
B — synthetic two-genome: flank-consistency attribution (flow alone is blind).
C — straddling arm: hard placement posterior across the junction.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from helixatlas_path.minimum_genome import attribut_by_flank_consistency
from helixatlas_path.occurrence_index import KMER
from helixatlas_path.placement_posterior import (
    decide_placement,
    fragment_placement_posterior,
    local_multiplicity,
)

RESULT = Path("results/kmer_sphere_v23_targeted.json")
QS = (10, 20, 30, 40)
FS = list(range(1, 21))


def _synthetic_major(seed: int = 7) -> tuple[str, int, int]:
    rng = np.random.default_rng(seed)
    bases = "ACGT"

    def rand(n: int) -> str:
        return "".join(rng.choice(list(bases), n))

    repeat = rand(300)  # long enough that R1 can sit deep in the repeat (Test C)
    major = rand(100) + repeat + rand(80) + repeat + rand(100)
    copy2_end = 100 + 300 + 80 + 300
    return major, copy2_end, 300


def test_a() -> dict:
    """Copy-level quality-weighted placement: BF vs (F, Q), and rule divergence."""
    rows = []
    for q in QS:
        p = 10.0 ** (-q / 10.0)
        odds = (1.0 - p) / p  # per-base match odds
        for f in FS:
            bf = odds ** f  # copy-level Bayes factor = odds^F
            mass = bf / (bf + 1.0)
            rows.append(
                {
                    "Q": q,
                    "F": f,
                    "bayes_factor": round(bf, 2),
                    "top_mass": round(mass, 6),
                    "bayes_commit": bf >= 20.0,
                    "mass_commit": mass >= 0.95,
                }
            )
    divergence = [r for r in rows if r["bayes_commit"] != r["mass_commit"]]
    # coordinate-level (1-base-shift) divergence, swept on a fine Q grid:
    # BF >= 20 iff Q >= 10*log10(21) ~= 13.22; mass >= 0.95 iff Q >= 10*log10(40) ~= 16.02.
    coord = {}
    for q in (10, 12, 13, 14, 15, 16, 17, 18, 20, 30, 40):
        p = 10.0 ** (-q / 10.0)
        bf = (1.0 - p) / p
        mass = 1.0 - 2.0 * p
        coord[q] = {
            "coordinate_bayes_factor": round(bf, 2),
            "coordinate_top_mass": round(mass, 4),
            "bayes_commit": bf >= 20.0,
            "mass_commit": mass >= 0.95,
        }
    coord_divergence = [q for q, c in coord.items() if c["bayes_commit"] != c["mass_commit"]]
    return {
        "copy_level_divergence_count": len(divergence),
        "copy_level_divergence": divergence,
        "coordinate_level": coord,
        "coordinate_divergence_Q_band": coord_divergence,
        "rows": rows,
    }


def test_b() -> dict:
    """Flank-consistency attribution: flow alone cannot split K=1+copy from K=2."""
    shared = ["ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"]
    distinct = ["ACGTACGTACGTACGTACGT", "TGCATGCATGCATGCATGCA"]
    return {
        "shared_flank_K": attribut_by_flank_consistency(shared),
        "distinct_flank_K": attribut_by_flank_consistency(distinct),
        "note": "flow ratio R=2 is identical in both loci; only the junction literal "
        "(repeat suffix + downstream flank prefix) distinguishes K=1+copy=2 from K=2.",
    }


def test_c(major: str, copy2_end: int) -> dict:
    """Hard placement posterior across the junction (loose/tight continuum).

    ``major`` has a 300 bp repeat so R1 can sit deep inside the repeat while
    R2's flank exposure sweeps 0..100 bp without R1 leaking into unique flank.
    """
    local_mu = local_multiplicity(major, KMER)
    rows = []
    for s in range(copy2_end - 210, copy2_end - 110):
        r1 = major[s : s + 100]
        r2 = major[s + 110 : s + 210]
        offsets, masses = fragment_placement_posterior(r1, r2, 110, major, local_mu, KMER)
        dec = decide_placement(offsets, masses)
        flank_exposure = (s + 210) - copy2_end
        rows.append(
            {
                "s": s,
                "flank_exposure_bp": flank_exposure,
                "bayes_factor": round(dec.bayes_factor, 2),
                "committed_offset": dec.committed_offset,
                "commit": dec.commit_bayes,
            }
        )
    commits = [r for r in rows if r["commit"]]
    first_commit_flank = min((r["flank_exposure_bp"] for r in commits), default=None)
    return {
        "rows": rows,
        "commit_threshold_flank_bp": first_commit_flank,
        "note": "hard posterior is binary at F>=20 bp (one full unique k-mer); "
        "the smooth continuum requires the quality-weighted soft posterior (Test A).",
    }


def run() -> dict:
    major, copy2_end, repeat_len = _synthetic_major()
    payload = {
        "experiment": "v23_targeted_tests",
        "spec": "docs/v23-targeted-tests-spec.md",
        "qualification_claimed": False,
        "test_a": test_a(),
        "test_b": test_b(),
        "test_c": test_c(major, copy2_end),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = run()
    a = payload["test_a"]
    print(f"elapsed {time.perf_counter() - started:.1f}s")
    print("Test A: copy-level divergence count =", a["copy_level_divergence_count"])
    for q, c in a["coordinate_level"].items():
        print(f"  Q={q}: coord BF={c['coordinate_bayes_factor']} "
              f"mass={c['coordinate_top_mass']} bayes={c['bayes_commit']} "
              f"mass_commit={c['mass_commit']}")
    print("Test B:", {k: v for k, v in payload["test_b"].items() if k != "note"})
    print("Test C: commit threshold flank =", payload["test_c"]["commit_threshold_flank_bp"], "bp")


if __name__ == "__main__":
    main()
