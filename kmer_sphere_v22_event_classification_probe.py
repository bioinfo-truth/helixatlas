"""V22 prototype: classify the V21z.2 controlled mutation positions by their
PathLanguage k-mer multiplicity.

Each informative-arm mutation (e1..e4) is either a resolvable unique-coordinate
variant (every overlapping k-mer has multiplicity 1) or a multi-coordinate
variant (some overlapping k-mer has multiplicity >=2).  This is the divergence
disambiguation of the V22 design, applied to the frozen V21z.2 loci.
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import kmer_sphere_v21z2_source_selection as v21z2

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = v21z2.SOURCE_CONTRACT
RESULT = Path("results/kmer_sphere_v22_event_classification_probe.json")
KMER = 20


def multiplicity_at(contigs: list[str], counts: Counter, context: str, position: int) -> int:
    """Maximum multiplicity of k-mers overlapping ``position``."""
    return max(
        counts[context[start : start + KMER]]
        for start in range(position - KMER + 1, position + 1)
        if 0 <= start and start + KMER <= len(context)
    )


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    rows = []
    for panel_row in source["panel"]:
        accession = panel_row["accession"]
        locus = panel_row["locus"]
        contigs = v21z2.v21z.load_contigs(v21z2.v21z.REPO_ROOT / panel_row["fasta_path"])
        context = contigs[locus["contig_index"]][
            locus["context_start"] : locus["context_start"] + locus["context_length"]
        ]
        counts: Counter = Counter()
        for contig in contigs:
            for start in range(len(contig) - KMER + 1):
                kmer = contig[start : start + KMER]
                if counts[kmer] < 3:
                    counts[kmer] += 1
        repeat_length = locus["repeat_length"]
        copy2_relative = locus["copy2_start"] - locus["context_start"]
        events = {
            "e1": 30 + repeat_length,               # 30 bp inside copy 1
            "e2": 130 + repeat_length,              # 30 bp into the spacer
            "e3": copy2_relative + repeat_length - 70,  # 30 bp inside copy 2
            "e4": copy2_relative + repeat_length + 30,  # 30 bp past copy 2
        }
        classified = {}
        for name, position in events.items():
            multiplicity = multiplicity_at(contigs, counts, context, position)
            classified[name] = {
                "position": position,
                "max_overlap_multiplicity": multiplicity,
                "kind": (
                    "unique_coordinate_variant"
                    if multiplicity == 1
                    else "multi_coordinate_variant"
                ),
            }
        rows.append(
            {
                "accession": accession,
                "repeat_length": repeat_length,
                "spacer_length": locus["spacer_length"],
                "events": classified,
                "multi_coordinate_event_count": sum(
                    1 for value in classified.values()
                    if value["kind"] == "multi_coordinate_variant"
                ),
            }
        )
    payload = {
        "experiment": "v22_event_classification_probe",
        "issue": ISSUE,
        "status": "diagnostic",
        "qualification_claimed": False,
        "source_contract_sha256": v21z2.v21z.file_sha256(SOURCE_CONTRACT),
        "rows": rows,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    for row in payload["rows"]:
        print(
            row["accession"],
            "L", row["repeat_length"], "spacer", row["spacer_length"],
            "multi_coord_events", row["multi_coordinate_event_count"],
            "|",
            " ".join(
                f"{name}={value['max_overlap_multiplicity']}"
                for name, value in row["events"].items()
            ),
        )


if __name__ == "__main__":
    main()
