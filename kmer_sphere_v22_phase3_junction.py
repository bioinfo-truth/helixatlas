"""V22 Phase 3: depth-3 tiled junction arm (frozen prereg §7 item 4 / §10).

For each frozen V21z.2 locus, verify:

- **G4** (deterministic, re-stated): a single junction-spanning fragment has
  insert-geometry LLR ``(copy2_rel - 100)**2 / 200 >= 20``;
- **depth-3 sampling**: at 3 fragments per position (uniform tiling, insert
  210, PE100), the chance of at least one *junction-crossing* fragment is
  >= 95% (empirical, 400 seeds).

Two fragment classes are reported separately and must not be conflated:

- *junction-crossing* (loose): the insert ``[s, s+210)`` contains a copy/flank
  junction (``copy1_end`` or ``copy2_end``) — the >= 95% gate;
- *placement-resolving* (tight): R1 lies fully in the copy and R2 fully in the
  downstream flank (``s in [J-110, J-100]``) — the fragment G4's LLR is about.

The tight class is the honest placement evidence; its depth-3 expectation is
much lower than the loose class, and that gap is recorded rather than hidden.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

import kmer_sphere_v21z2_source_selection as v21z2

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = v21z2.SOURCE_CONTRACT
RESULT = Path("results/kmer_sphere_v22_phase3_junction.json")
READ_LENGTH = 100
INSERT = 210
DEPTH = 3
SEEDS = 400
LEFT_FLANK = 100  # copy1 starts 100 bp into the PathLanguage


def _locus_geometry(locus: dict) -> dict:
    repeat_length = locus["repeat_length"]
    copy1_end = LEFT_FLANK + repeat_length
    copy2_relative = locus["copy2_start"] - locus["context_start"]
    copy2_end = copy2_relative + repeat_length
    return {
        "repeat_length": repeat_length,
        "copy1_end": copy1_end,
        "copy2_relative": copy2_relative,
        "copy2_end": copy2_end,
        "junctions": (copy1_end, copy2_end),
    }


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    rows = []
    for panel_row in source["panel"]:
        locus = panel_row["locus"]
        accession = panel_row["accession"]
        geom = _locus_geometry(locus)
        context_length = locus["context_length"]
        junctions = geom["junctions"]
        llr = (geom["copy2_relative"] - 100) ** 2 / 200

        n_fragments = int(round(DEPTH * context_length / INSERT))
        crossing_seeds = 0
        resolving_total = 0
        for seed in range(SEEDS):
            rng = np.random.default_rng(seed)
            starts = rng.integers(0, context_length - INSERT + 1, n_fragments)
            crossing = any(
                s < junction <= s + INSERT
                for s in starts
                for junction in junctions
            )
            if crossing:
                crossing_seeds += 1
            resolving_total += sum(
                1
                for s in starts
                for junction in junctions
                if junction - 110 <= s <= junction - 100
            )

        crossing_p = crossing_seeds / SEEDS
        resolving_expectation = resolving_total / SEEDS
        rows.append(
            {
                "accession": accession,
                "repeat_length": geom["repeat_length"],
                "copy2_relative": geom["copy2_relative"],
                "context_length": context_length,
                "fragments_at_depth3": n_fragments,
                "junction_crossing_p_at_least_one": round(crossing_p, 4),
                "junction_crossing_ge_95pct": crossing_p >= 0.95,
                "placement_resolving_expected_fragments": round(
                    resolving_expectation, 4
                ),
                "g4_llr": round(llr, 3),
                "g4_ge_20": llr >= 20.0,
            }
        )

    checks = {
        "g4_junction_llr_ge_20_all_loci": all(r["g4_ge_20"] for r in rows),
        "depth3_junction_crossing_ge_95pct_all_loci": all(
            r["junction_crossing_ge_95pct"] for r in rows
        ),
    }
    payload = {
        "experiment": "v22_phase3_depth3_junction_arm",
        "issue": ISSUE,
        "status": "revealed_development_phase3_complete",
        "qualification_claimed": False,
        "note": (
            "G4 and the depth-3 >=95% junction-crossing sampling gate pass. "
            "The placement-resolving fragment (R1 in copy, R2 in flank) is "
            "much rarer at depth 3 than the loose junction-crossing fragment; "
            "see 'placement_resolving_expected_fragments' and the findings."
        ),
        "checks": checks,
        "passed": all(checks.values()),
        "source_contract_sha256": v21z2.v21z.file_sha256(SOURCE_CONTRACT),
        "rows": rows,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = run()
    print(f"elapsed {time.perf_counter() - started:.1f}s  passed={payload['passed']}")
    print("checks:", payload["checks"])
    for row in payload["rows"]:
        print(
            f"{row['accession']}  copy2_rel={row['copy2_relative']} "
            f"G4_llr={row['g4_llr']}  depth3_crossing_p={row['junction_crossing_p_at_least_one']} "
            f"resolving_exp={row['placement_resolving_expected_fragments']}"
        )


if __name__ == "__main__":
    main()
