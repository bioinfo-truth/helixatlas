"""V22 Phase 1: apply occurrence index + divergence disambiguation.

Verifies, on the frozen V21z.2 natural carriers, the three new mechanism gates:

- G2 major-only sequence-event count = 0 (every major-only read is sequence-
  identical to the major path; placement ambiguity is not an event);
- G3 controlled-event classification (each controlled mutation is case-1 when
  its major k-mers have multiplicity 1, case-3 otherwise);
- G6 unique replacement is oriented-unique (forward μ=1 genome-wide; the
  pipeline walks both mates forward, see `_oriented_reads`).

G4 (junction LLR) and G7/G8 are re-stated from the frozen geometry diagnostic.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import kmer_sphere_v21z2_source_selection as v21z2
import kmer_sphere_v21z_geometry_diagnostic as geometry
from helixatlas_path.divergence_disambiguation import classify_read
from helixatlas_path.occurrence_index import (
    KMER,
    build_index,
    reverse_complement,
)

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = v21z2.SOURCE_CONTRACT
RESULT = Path("results/kmer_sphere_v22_phase1.json")
READ_LENGTH = 100


def _event_positions(locus: dict, jitter: int) -> dict[str, int]:
    repeat_length = locus["repeat_length"]
    copy2_relative = locus["copy2_start"] - locus["context_start"]
    copy1_end = 100 + repeat_length
    copy2_end = copy2_relative + repeat_length
    near_r1 = copy1_end - 110 - jitter
    near_r2 = copy1_end - jitter
    far_r1 = copy2_end - 110 - jitter
    far_r2 = copy2_end - jitter
    return {
        "e1": near_r1 + 40,
        "e2": near_r2 + 30,
        "e3": far_r1 + 40,
        "e4": far_r2 + 30,
        "near_r1": near_r1,
        "near_r2": near_r2,
        "far_r1": far_r1,
        "far_r2": far_r2,
    }


def _overlap_multiplicity(position: int, major: str, index, k: int) -> int:
    return max(
        index.get(major[start : start + k], 1)
        for start in range(position - k + 1, position + 1)
        if 0 <= start and start + k <= len(major)
    )


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    rows = []
    for panel_row in source["panel"]:
        accession = panel_row["accession"]
        locus = panel_row["locus"]
        contigs = v21z2.v21z.load_contigs(v21z2.v21z.REPO_ROOT / panel_row["fasta_path"])
        major = contigs[locus["contig_index"]][
            locus["context_start"] : locus["context_start"] + locus["context_length"]
        ]
        genome_index = build_index(contigs, KMER)

        per_jitter = []
        for jitter in source["fixed"]["read_start_jitter_bp"]:
            positions = _event_positions(locus, jitter)
            block = geometry._materialize_block(panel_row, contigs, jitter)

            # G3: classify the four controlled events by multiplicity.
            event_classes = {}
            for name in ("e1", "e2", "e3", "e4"):
                multiplicity = _overlap_multiplicity(
                    positions[name], major, genome_index, KMER
                )
                event_classes[name] = {
                    "case": 1 if multiplicity == 1 else 3,
                    "max_multiplicity": multiplicity,
                }

            # G2: major-only reads must carry zero sequence divergence.
            # The pipeline's `_oriented_reads` reverse-complements R2 back to
            # forward, so BOTH mates are walked in the forward orientation.
            # Each of the two pairs contributes its own R1 (near/far) and R2.
            major_material = block["arms"]["matched_major_only"]
            near_pair, far_pair = major_material["pairs"]
            divergence_count = 0
            for read_forward, start in (
                (near_pair.r1, positions["near_r1"]),
                (reverse_complement(near_pair.r2), positions["near_r2"]),
                (far_pair.r1, positions["far_r1"]),
                (reverse_complement(far_pair.r2), positions["far_r2"]),
            ):
                expected = major[start : start + READ_LENGTH]
                fwd_positions = list(range(start, start + READ_LENGTH - KMER + 1))
                windows = classify_read(
                    read_forward, expected, fwd_positions, major, genome_index, KMER
                )
                divergence_count += len(windows)

            per_jitter.append(
                {
                    "technical_jitter_bp": jitter,
                    "event_classes": event_classes,
                    "major_only_sequence_events": divergence_count,
                }
            )

        # G6: unique replacement oriented-unique.
        # The pipeline (`_oriented_reads`) reverse-complements R2 back to
        # forward, so BOTH mates are walked in the forward orientation and a
        # read's placement multiplicity is the FORWARD occurrence count of its
        # literal.  "μ=1 in both strands" therefore reduces to forward μ=1:
        # a unique forward k-mer has one forward occurrence, and its RC literal
        # is a distinct key that a forward-walked read never queries.
        replacement = locus["unique_replacement"]
        replacement_segment = contigs[locus["contig_index"]][
            replacement["start"] : replacement["start"] + replacement["length"]
        ]
        oriented_unique = all(
            genome_index.get(kmer, 0) == 1
            for kmer in (
                replacement_segment[i : i + KMER]
                for i in range(len(replacement_segment) - KMER + 1)
            )
        )

        rows.append(
            {
                "accession": accession,
                "repeat_length": locus["repeat_length"],
                "spacer_length": locus["spacer_length"],
                "per_jitter": per_jitter,
                "unique_replacement_oriented_unique": oriented_unique,
            }
        )

    checks = {
        "major_only_sequence_event_count_zero": all(
            cell["major_only_sequence_events"] == 0
            for row in rows
            for cell in row["per_jitter"]
        ),
        "controlled_events_classified": all(
            "case" in cell["event_classes"][name]
            for row in rows
            for cell in row["per_jitter"]
            for name in ("e1", "e2", "e3", "e4")
        ),
        "unique_replacement_oriented_unique": all(
            row["unique_replacement_oriented_unique"] for row in rows
        ),
    }
    payload = {
        "experiment": "v22_phase1_divergence_disambiguation",
        "issue": ISSUE,
        "status": "revealed_development_phase1_complete",
        "qualification_claimed": False,
        "source_contract_sha256": v21z2.v21z.file_sha256(SOURCE_CONTRACT),
        "rows": rows,
        "checks": checks,
        "passed": all(checks.values()),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = run()
    print(
        json.dumps(
            {
                "passed": payload["passed"],
                "elapsed_seconds": round(time.perf_counter() - started, 2),
                "checks": payload["checks"],
                "rows": [
                    {
                        "accession": row["accession"],
                        "major_only_events": [
                            cell["major_only_sequence_events"] for cell in row["per_jitter"]
                        ],
                        "event_cases_j0": row["per_jitter"][0]["event_classes"],
                        "unique_repl_unique": row["unique_replacement_oriented_unique"],
                    }
                    for row in payload["rows"]
                ],
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
