"""V22 prototype: how low can paired-link + insert geometry push the depth floor?

For each frozen V21z.2 PathLanguage, quantify the insert-geometry log-likelihood
ratio (LLR) of a single junction fragment between the correct copy placement
and the wrong one, plus the depth needed to sample that junction at uniform
coverage.  This isolates placement/copy-existence evidence (low-depth) from
flow-based multiplicity counting (depth-dependent).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import kmer_sphere_v21z2_source_selection as v21z2

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = v21z2.SOURCE_CONTRACT
RESULT = Path("results/kmer_sphere_v22_junction_geometry_probe.json")
READ_LENGTH = 100
INSERT_MEAN = 210.0
INSERT_SD = 10.0
JUNCTION_WINDOW_BP = 20  # a fragment whose mate starts within this window is junction-spanning


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    rows = []
    for panel_row in source["panel"]:
        locus = panel_row["locus"]
        repeat_length = locus["repeat_length"]
        copy2_relative = locus["copy2_start"] - locus["context_start"]
        context_length = locus["context_length"]

        # Near fragment: R1 = [copy1_end-110, copy1_end-10), R2 = [copy1_end, +100).
        # Wrong placement (R1 in copy2) implies R2 must sit 110 bp after copy2_end
        # with a negative realized insert relative to the spacer anchor: impossible.
        near_wrong_insert = 310 - copy2_relative

        # Far fragment: R1 = [copy2_end-110, copy2_end-10), R2 = [copy2_end, +100).
        # Correct placement realizes insert 210.  Wrong placement (R1 in copy1)
        # forces the same downstream mate to imply insert copy2_relative + 110.
        far_wrong_insert = copy2_relative + 110
        far_llr = (INSERT_MEAN - far_wrong_insert) ** 2 / (2 * INSERT_SD**2)

        # Depth to sample at least one mate start inside the junction window at
        # uniform coverage: expected count = depth * window / read_length.
        depth_for_one_junction_read = READ_LENGTH / JUNCTION_WINDOW_BP

        rows.append(
            {
                "accession": panel_row["accession"],
                "repeat_length": repeat_length,
                "copy2_relative": copy2_relative,
                "context_length": context_length,
                "near_wrong_insert_bp": near_wrong_insert,
                "near_placement": (
                    "impossible" if near_wrong_insert <= 0 else "disambiguated_by_llr"
                ),
                "far_wrong_insert_bp": far_wrong_insert,
                "far_insert_llr": round(far_llr, 3),
                "far_placement_resolved_by_one_fragment": far_llr > 20.0,
                "uniform_depth_to_sample_one_junction_fragment": depth_for_one_junction_read,
            }
        )
    payload = {
        "experiment": "v22_junction_geometry_probe",
        "issue": ISSUE,
        "status": "diagnostic",
        "qualification_claimed": False,
        "source_contract_sha256": v21z2.v21z.file_sha256(SOURCE_CONTRACT),
        "rows": rows,
        "conclusion_key": (
            "one junction fragment resolves placement with insert-geometry LLR "
            "proportional to (copy separation)^2; multiplicity counting still "
            "needs depth, but placement and copy-existence do not"
        ),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    for row in payload["rows"]:
        print(
            row["accession"],
            "copy2_rel", row["copy2_relative"],
            "| near", row["near_placement"],
            "| far wrong-insert", row["far_wrong_insert_bp"], "LLR", row["far_insert_llr"],
            "| depth-to-sample-junction ~", row["uniform_depth_to_sample_one_junction_fragment"],
        )


if __name__ == "__main__":
    main()
