"""V22 feasibility probe: is V21z.2's major-only "alternate event" actually
placement multiplicity (coordinate ambiguity) rather than a sequence variant?

For each of the six frozen V21z.2 natural loci this computes the
genome-wide multiplicity of every PathLanguage 20-mer, rebuilds the major-only
arm's raw-read factor graph, and checks whether every reported path event
falls on k-mers of multiplicity >= 2.  It is a diagnostic, not a gate or a
freeze.
"""

from __future__ import annotations

import json
import time
from collections import Counter
from pathlib import Path

import kmer_sphere_v21w_phase_observable as v21w
import kmer_sphere_v21z2_source_selection as v21z2
import kmer_sphere_v21z_geometry_diagnostic as geometry
from helixatlas_path.raw_read_soft_factors import (
    RawReadSoftFactorConfig,
    extract_raw_read_soft_factor_graph,
)

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = v21z2.SOURCE_CONTRACT
RESULT = Path("results/kmer_sphere_v22_multiplicity_probe.json")
KMER = 20


def genome_multiplicity(contigs: list[str]) -> Counter:
    """Count each k-mer genome-wide, capped at 3 to bound memory/time."""
    counts: Counter = Counter()
    for contig in contigs:
        for start in range(len(contig) - KMER + 1):
            kmer = contig[start : start + KMER]
            if counts[kmer] < 3:
                counts[kmer] += 1
    return counts


def carrier_multiplicity(context: str, counts: Counter) -> list[int]:
    """Per-position multiplicity of each k-mer in the PathLanguage context."""
    return [
        counts[context[start : start + KMER]]
        for start in range(len(context) - KMER + 1)
    ]


def probe() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    fixed = source["fixed"]
    rows = []
    for panel_row in source["panel"]:
        accession = panel_row["accession"]
        contigs = v21z2.v21z.load_contigs(v21z2.v21z.REPO_ROOT / panel_row["fasta_path"])
        locus = panel_row["locus"]
        context = contigs[locus["contig_index"]][
            locus["context_start"] : locus["context_start"] + locus["context_length"]
        ]
        counts = genome_multiplicity(contigs)
        multiplicity = carrier_multiplicity(context, counts)
        max_multiplicity = max(multiplicity)
        ambiguous_fraction = sum(1 for m in multiplicity if m >= 2) / len(multiplicity)

        # Rebuild the major-only arm graph (jitter 0) and read its events.
        block = geometry._materialize_block(panel_row, contigs, 0)
        material = block["arms"]["matched_major_only"]
        config = RawReadSoftFactorConfig(
            fixed["kmer"], locus["path_start"], locus["path_end"]
        )
        graph = extract_raw_read_soft_factor_graph(
            material["pairs"], material["major"], config
        )
        events = [
            component
            for component in graph.components
            if component.component_id.startswith("path-event:")
        ]
        event_windows = []
        all_on_multiplicity = True
        for event in events:
            start = event.boundary.start_coordinate + locus["path_start"]
            end = event.boundary.end_coordinate + locus["path_start"]
            # k-mer positions that start within the event window (the window
            # is the bubble span; a bubble can straddle unique<->ambiguous).
            window_multiplicities = [
                counts[context[i : i + KMER]]
                for i in range(start, end + 1)
                if i + KMER <= len(context)
            ]
            on_multiplicity = bool(window_multiplicities) and all(
                m >= 2 for m in window_multiplicities
            )
            all_on_multiplicity = all_on_multiplicity and on_multiplicity
            event_windows.append(
                {
                    "path_relative_start": event.boundary.start_coordinate,
                    "path_relative_end": event.boundary.end_coordinate,
                    "window_min_multiplicity": min(window_multiplicities, default=0),
                    "window_max_multiplicity": max(window_multiplicities, default=0),
                    "fully_ambiguous_window": on_multiplicity,
                }
            )
        rows.append(
            {
                "accession": accession,
                "repeat_length": locus["repeat_length"],
                "spacer_length": locus["spacer_length"],
                "context_length": locus["context_length"],
                "carrier_max_kmer_multiplicity": max_multiplicity,
                "ambiguous_kmer_fraction": round(ambiguous_fraction, 6),
                "major_only_event_count": len(events),
                "alternate_event_count": len(events),
                "all_events_on_multiplicity": all_on_multiplicity,
                "event_windows": event_windows,
            }
        )
        del counts
    payload = {
        "experiment": "v22_carrier_multiplicity_probe",
        "issue": ISSUE,
        "status": "diagnostic",
        "qualification_claimed": False,
        "source_contract_sha256": v21z2.v21z.file_sha256(SOURCE_CONTRACT),
        "rows": rows,
        "hypothesis": (
            "every major-only path event falls on k-mers of multiplicity >= 2, "
            "i.e. they are coordinate ambiguities (placements), not sequence variants"
        ),
        "hypothesis_holds": all(row["all_events_on_multiplicity"] for row in rows),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = probe()
    print(
        json.dumps(
            {
                "hypothesis_holds": payload["hypothesis_holds"],
                "elapsed_seconds": round(time.perf_counter() - started, 2),
                "rows": [
                    {
                        "accession": row["accession"],
                        "max_mult": row["carrier_max_kmer_multiplicity"],
                        "ambiguous_frac": row["ambiguous_kmer_fraction"],
                        "events": row["major_only_event_count"],
                        "all_on_mult": row["all_events_on_multiplicity"],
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
