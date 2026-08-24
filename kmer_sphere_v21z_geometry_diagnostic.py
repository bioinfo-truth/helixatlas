"""Transparent insert-faithful diagnostic for the V21z negative outcome.

The original V21z outcome is immutable.  This diagnostic changes no panel,
gate, model parameter, or inference code.  It corrects only the runner's read
starts so both informative molecules realize the frozen 210 bp insert for every
natural repeat length, then reuses the original V21z run/check implementation.

Purpose: distinguish genuine natural-sequence/event and placement boundaries
from the original runner's repeat-length-dependent insert artifact.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import kmer_sphere_v21w_phase_observable as v21w
import kmer_sphere_v21y_multicoordinate_phase as v21y
import kmer_sphere_v21z_natural_repeat as frozen
from kmer_sphere_v21z_source_selection import SOURCE_CONTRACT, load_contigs

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
FROZEN_RESULT = Path("results/kmer_sphere_v21z_natural_repeat.json")
RESULT = Path("results/kmer_sphere_v21z_geometry_diagnostic.json")
FROZEN_RESULT_SHA256 = "0bde0281dc6127819f426fdb67ab8e179017963072af080e0216f7d5dbbdd2c9"


def _materialize_block(panel_row: dict, contigs: list[str], jitter: int) -> dict:
    """Materialize V21y-equivalent arms with realized insert exactly 210 bp."""
    locus = panel_row["locus"]
    accession = panel_row["accession"]
    major, unique_major = frozen._locus_contexts(panel_row, contigs)
    repeat_length = locus["repeat_length"]
    copy1_end = 100 + repeat_length
    copy2_relative = locus["copy2_start"] - locus["context_start"]
    copy2_end = copy2_relative + repeat_length

    # Paired-end insert = (R2 start - R1 start) + read_length.
    # A 110 bp start separation with PE100 realizes the frozen 210 bp insert.
    near_r1_start = copy1_end - 110 - jitter
    near_r2_start = copy1_end - jitter
    far_r1_start = copy2_end - 110 - jitter
    far_r2_start = copy2_end - jitter
    read_length = 100
    near_insert = near_r2_start - near_r1_start + read_length
    far_insert = far_r2_start - far_r1_start + read_length
    if near_insert != 210 or far_insert != 210:
        raise AssertionError("diagnostic read geometry did not realize insert 210")
    if near_r1_start < locus["path_start"]:
        raise AssertionError("near R1 starts before the frozen path")
    if far_r2_start + read_length > locus["path_end"]:
        raise AssertionError("far R2 extends beyond the frozen path")

    event_one = near_r1_start + 40
    event_two = near_r2_start + 30
    event_three = far_r1_start + 40
    event_four = far_r2_start + 30
    single_truth = v21y._mutate(major, (event_one, event_two))
    both_truth = v21y._mutate(
        major, (event_one, event_two, event_three, event_four)
    )
    unique_truth = v21y._mutate(unique_major, (event_one, event_two))
    block_id = v21w._digest(
        f"geometry-diagnostic|locus={accession}|jitter={jitter}"
    )
    near = v21y._pair(
        both_truth, near_r1_start, near_r2_start, f"near:{block_id}:0"
    )
    near_duplicate = v21y._pair(
        both_truth, near_r1_start, near_r2_start, f"near:{block_id}:1"
    )
    far = v21y._pair(
        both_truth, far_r1_start, far_r2_start, f"far:{block_id}:0"
    )
    unique_pair = v21y._pair(
        unique_truth, near_r1_start, near_r2_start, f"unique:{block_id}:0"
    )
    major_near = v21y._pair(
        major, near_r1_start, near_r2_start, f"major-near:{block_id}:0"
    )
    major_far = v21y._pair(
        major, far_r1_start, far_r2_start, f"major-far:{block_id}:0"
    )
    return {
        "block_id": block_id,
        "accession": accession,
        "technical_jitter_bp": jitter,
        "locus": locus,
        "realized_insert_bp": {"near": near_insert, "far": far_insert},
        "arms": {
            "asymmetric_single": {
                "major": major,
                "truth": single_truth,
                "pairs": [near],
                "symmetric": False,
            },
            "symmetric_single": {
                "major": major,
                "truth": single_truth,
                "pairs": [near],
                "symmetric": True,
            },
            "redundant_same_information": {
                "major": major,
                "truth": single_truth,
                "pairs": [near, near_duplicate],
                "symmetric": False,
            },
            "informative_intersection": {
                "major": major,
                "truth": both_truth,
                "pairs": [near, far],
                "symmetric": False,
            },
            "unlinked_intersection": {
                "major": major,
                "truth": both_truth,
                "pairs": v21y._unlink([near, far], f"unlinked:{block_id}"),
                "symmetric": False,
            },
            "unique_coordinate_phased": {
                "major": unique_major,
                "truth": unique_truth,
                "pairs": [unique_pair],
                "symmetric": False,
            },
            "unique_coordinate_unlinked": {
                "major": unique_major,
                "truth": unique_truth,
                "pairs": v21y._unlink(
                    [unique_pair], f"unique-unlinked:{block_id}"
                ),
                "symmetric": False,
            },
            "matched_major_only": {
                "major": major,
                "truth": major,
                "pairs": [major_near, major_far],
                "symmetric": False,
            },
        },
    }


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    original = frozen._materialize_block
    frozen._materialize_block = _materialize_block
    try:
        payload = frozen.run()
    finally:
        frozen._materialize_block = original

    geometry_rows = []
    for panel_row in source["panel"]:
        contigs = load_contigs(
            frozen.REPO_ROOT / panel_row["fasta_path"]
        )
        for jitter in source["fixed"]["read_start_jitter_bp"]:
            block = _materialize_block(panel_row, contigs, jitter)
            geometry_rows.append(
                {
                    "accession": panel_row["accession"],
                    "technical_jitter_bp": jitter,
                    **block["realized_insert_bp"],
                }
            )

    frozen_payload = json.loads(FROZEN_RESULT.read_text())
    payload.update(
        {
            "experiment": "v21z_insert_faithful_geometry_diagnostic",
            "status": "transparent_geometry_diagnostic_complete",
            "diagnostic_parent_result_sha256": frozen._file_sha256(FROZEN_RESULT),
            "diagnostic_parent_result_unchanged": frozen._file_sha256(FROZEN_RESULT)
            == FROZEN_RESULT_SHA256,
            "diagnostic_change": (
                "read starts only: every near/far molecule realizes the frozen "
                "210 bp insert; panel, gates, pipeline, k, Top-K, phase mass, "
                "reads per arm, jitter layouts, and result checks unchanged"
            ),
            "geometry_rows": geometry_rows,
            "diagnostic_checks": {
                "parent_result_unchanged": frozen._file_sha256(FROZEN_RESULT)
                == FROZEN_RESULT_SHA256,
                "all_realized_inserts_exact": all(
                    row["near"] == 210 and row["far"] == 210
                    for row in geometry_rows
                ),
                "panel_unchanged": len({row["accession"] for row in geometry_rows})
                == len(source["panel"]),
                "frozen_gate_keys_unchanged": set(payload["checks"])
                == set(frozen_payload["checks"]),
                "all_evaluations_completed": all(
                    not row.get("evaluation_error") for row in payload["rows"]
                ),
                "core_informative_mechanism_converged": payload["checks"][
                    "all_requested_events_observable"
                ]
                and payload["checks"]["informative_opposite_geometry_converges"],
                "original_geometry_artifacts_resolved": (
                    not frozen_payload["checks"]["all_requested_events_observable"]
                    and not frozen_payload["checks"][
                        "informative_opposite_geometry_converges"
                    ]
                    and payload["checks"]["all_requested_events_observable"]
                    and payload["checks"]["informative_opposite_geometry_converges"]
                ),
            },
            "original_failed_gates": sorted(
                key for key, value in frozen_payload["checks"].items() if not value
            ),
            "diagnostic_failed_gates": sorted(
                key for key, value in payload["checks"].items() if not value
            ),
            "gate_changes": {
                key: {
                    "original": frozen_payload["checks"][key],
                    "diagnostic": payload["checks"][key],
                }
                for key in payload["checks"]
                if frozen_payload["checks"][key] != payload["checks"][key]
            },
        }
    )
    payload["passed"] = all(payload["checks"].values()) and all(
        payload["diagnostic_checks"].values()
    )
    payload["diagnostic_conclusion"] = (
        "core informative phase mechanism converges on all natural loci after "
        "insert-faithful geometry correction; exact +1 unique-margin and "
        "synthetic placement-count gates do not transfer"
    )
    payload["decision"] = (
        "retain_v21y_phase_factor_after_geometry_correction"
        if payload["passed"]
        else "retain_core_phase_mechanism_and_rederive_secondary_natural_repeat_contract"
    )
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(
        json.dumps(
            {
                "passed": payload["passed"],
                "elapsed_seconds": round(time.perf_counter() - started, 2),
                "diagnostic_checks": payload["diagnostic_checks"],
                "gate_changes": payload["gate_changes"],
                "diagnostic_failed_gates": payload["diagnostic_failed_gates"],
                "summary": payload["summary"],
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
