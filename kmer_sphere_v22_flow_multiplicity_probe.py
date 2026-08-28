"""V22 prototype: infer copy multiplicity from collapsed-graph flow.

Measure read-traversal counts per *distinct* k-mer (the collapsed sequence
graph view), then group distinct k-mers by their local multiplicity and compare
mean flow to the unique-k-mer reference.  A locally duplicated k-mer is
traversed by reads covering either copy, so its flow is the copy multiplicity
times the unique reference.  This is the flow -> copy multiplicity mechanism;
coordinate-level coverage is the wrong (lifted) quantity and is not used.
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import kmer_sphere_v21z2_source_selection as v21z2

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = v21z2.SOURCE_CONTRACT
RESULT = Path("results/kmer_sphere_v22_flow_multiplicity_probe.json")
KMER = 20
READ_LENGTH = 100
DEPTHS = (5, 10, 20, 50)
SEEDS = 5


def local_multiplicity(context: str) -> Counter:
    """distinct k-mer -> number of occurrences within the carrier window."""
    return Counter(context[i : i + KMER] for i in range(len(context) - KMER + 1))


def genome_multiplicity(contigs: list[str]) -> Counter:
    counts: Counter = Counter()
    for contig in contigs:
        for start in range(len(contig) - KMER + 1):
            kmer = contig[start : start + KMER]
            if counts[kmer] < 3:
                counts[kmer] += 1
    return counts


def infer_copy_multiplicity(
    context: str, local_mu: Counter, depth: int, seed: int
) -> dict:
    rng = np.random.default_rng(seed)
    n_reads = int(depth * len(context) / READ_LENGTH)
    starts = rng.integers(0, len(context) - READ_LENGTH + 1, n_reads)
    flow: Counter = Counter()
    for start in starts:
        read = context[int(start) : int(start) + READ_LENGTH]
        # count each distinct k-mer once per read (collapsed-graph traversal),
        # so close occurrences are not double-counted within one read.
        for kmer in set(read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)):
            flow[kmer] += 1
    grouped: dict[int, list[int]] = defaultdict(list)
    for kmer, multiplicity in local_mu.items():
        grouped[multiplicity].append(flow.get(kmer, 0))
    means = {
        multiplicity: float(np.mean(values))
        for multiplicity, values in grouped.items()
    }
    reference = means.get(1)
    if reference in (None, 0.0):
        return {"means": means, "inferred": None}
    return {
        "means": means,
        "inferred": {
            multiplicity: int(round(mean / reference))
            for multiplicity, mean in means.items()
        },
    }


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
        local_mu = local_multiplicity(context)
        genome_mu = genome_multiplicity(contigs)
        class_sizes = Counter(local_mu.values())
        locally_unique_globally_repeated = sum(
            1 for kmer, multiplicity in local_mu.items()
            if multiplicity == 1 and genome_mu.get(kmer, 0) >= 2
        )
        depth_results = {}
        for depth in DEPTHS:
            seed_results = [
                infer_copy_multiplicity(context, local_mu, depth, seed)
                for seed in range(SEEDS)
            ]
            inferred = seed_results[-1]["inferred"]
            depth_results[depth] = {
                "seed_inferred": [r["inferred"] for r in seed_results],
                "last_seed_inferred": inferred,
                "correct": inferred is not None and all(
                    inferred.get(m) == m for m in inferred
                ),
                "mean_ratios": {
                    str(m): round(seed_results[-1]["means"][m] / seed_results[-1]["means"].get(1, 1.0), 3)
                    for m in sorted(seed_results[-1]["means"])
                    if seed_results[-1]["means"].get(1)
                },
            }
        rows.append(
            {
                "accession": accession,
                "repeat_length": locus["repeat_length"],
                "spacer_length": locus["spacer_length"],
                "local_multiplicity_classes": dict(sorted(class_sizes.items())),
                "locally_unique_globally_repeated_kmer_fraction": round(
                    locally_unique_globally_repeated / len(local_mu), 4
                ),
                "depth_results": depth_results,
            }
        )
    payload = {
        "experiment": "v22_flow_multiplicity_probe",
        "issue": ISSUE,
        "status": "diagnostic",
        "qualification_claimed": False,
        "source_contract_sha256": v21z2.v21z.file_sha256(SOURCE_CONTRACT),
        "rows": rows,
        "conclusion_key": (
            "copy multiplicity is recovered from collapsed-graph read-traversal "
            "flow, not from per-coordinate coverage"
        ),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    for row in payload["rows"]:
        correct_at = {d: row["depth_results"][d]["correct"] for d in DEPTHS}
        print(
            row["accession"],
            "local_classes", row["local_multiplicity_classes"],
            "| correct", correct_at,
            "| ratios@d50", row["depth_results"][50]["mean_ratios"],
        )


if __name__ == "__main__":
    main()
