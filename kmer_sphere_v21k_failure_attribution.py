"""Attribute the frozen V21k qualification failures without changing the caller."""

from __future__ import annotations

import copy
import json
from collections import Counter

from pilot import reverse_complement

import kmer_sphere_v21f3_pair_constraints as f3
import kmer_sphere_v21k_genome_disjoint_qualification as v21k
from helixatlas_path import SphereEvidenceConfig, build_pair_independent_e0
from kmer_sphere_v21c_repeat_remediation import _truth


RESULT = v21k.RESULT.with_name("kmer_sphere_v21k_failure_attribution.json")


def _minimum_hamming(word: str, sequence: str) -> int:
    return min(
        sum(left != right for left, right in zip(word, sequence[start:], strict=False))
        for start in range(len(sequence) - len(word) + 1)
    )


def run() -> dict:
    qualification = json.loads(v21k.RESULT.read_text())
    contract = json.loads(v21k.CONTRACT.read_text())
    source = json.loads(v21k.SOURCE_CONTRACT.read_text())
    generator = copy.deepcopy(json.loads(f3.CONTRACT.read_text()))
    generator["strata"]["long_pair_geometry_identifiable"]["technical_seeds"] = [
        contract["technical_seed"]
    ]
    panel, sequences = v21k.v21j3._load_panel(source)
    lookup = {
        (genome["accession"], locus["locus_id"]): (genome, locus)
        for genome in panel
        for locus in genome["loci"]
    }
    config = SphereEvidenceConfig(**contract["path_carrier"])
    false_ids = {
        row["cell_id"]
        for row in qualification["rows"]
        if row["sample_type"] == "no_target" and row["h1_emitted"]
    }
    false_factors = []
    for cell in f3._long_cells(generator, source):
        if cell["cell_id"] not in false_ids:
            continue
        genome, locus = lookup[(cell["accession"], cell["locus_id"])]
        local, _alternate, _truth_path = _truth(
            genome, locus, sequences, source
        )
        evidence = build_pair_independent_e0(cell["pairs"], local, config)
        reads = []
        for pair in cell["pairs"]:
            reads.extend(
                (
                    (f"{pair.pair_id}/R1", pair.r1, pair.q1),
                    (
                        f"{pair.pair_id}/R2",
                        reverse_complement(pair.r2),
                        pair.q2[::-1],
                    ),
                )
            )
        for factor in evidence.factors:
            edge_rows = []
            supporting_sets = []
            for left, right in factor.edges:
                word = left + right[-1]
                supporting = {
                    name for name, sequence, _quality in reads if word in sequence
                }
                supporting_sets.append(supporting)
                edge_rows.append(
                    {
                        "word": word,
                        "read_support": evidence.support_by_edge[(left, right)],
                        "supporting_reads": sorted(supporting),
                        "minimum_hamming_to_major_21mer": _minimum_hamming(
                            word, local
                        ),
                    }
                )
            shared = set.intersection(*supporting_sets) if supporting_sets else set()
            qualities = {
                ord(quality[0]) - 33
                for name, _sequence, quality in reads
                if name in shared
            }
            false_factors.append(
                {
                    "cell_id": cell["cell_id"],
                    "accession": cell["accession"],
                    "context": cell["context"],
                    "geometry": cell["geometry"],
                    "pair_count": len(cell["pairs"]),
                    "factor_id": factor.factor_id,
                    "factor_edge_count": len(factor.edges),
                    "edge_support_counts": dict(
                        sorted(
                            Counter(
                                row["read_support"] for row in edge_rows
                            ).items()
                        )
                    ),
                    "minimum_hamming_counts": dict(
                        sorted(
                            Counter(
                                row["minimum_hamming_to_major_21mer"]
                                for row in edge_rows
                            ).items()
                        )
                    ),
                    "shared_supporting_reads": sorted(shared),
                    "shared_supporting_read_count": len(shared),
                    "uniform_phred_scores": sorted(qualities),
                    "bridge_walk_count": evidence.audit["bridge"].get(
                        "bridge_walk_count", 0
                    ),
                    "edges": edge_rows,
                }
            )

    positive_correct = [
        row
        for row in qualification["rows"]
        if row["sample_type"] == "two_strain" and row["arm"] == "correct"
    ]
    e0_absent = Counter(
        (row["geometry"], row["context"])
        for row in positive_correct
        if not row["e0_truth_accepted"]
    )
    observable_lost = [
        {
            key: row[key]
            for key in (
                "cell_id",
                "accession",
                "context",
                "geometry",
                "pair_opinion_count",
                "opinions_with_members",
                "paired_status",
                "truth_after_pair",
            )
        }
        for row in positive_correct
        if row["e0_truth_accepted"] and not row["recovered"]
    ]
    return {
        "schema_version": 1,
        "experiment": "v21k_frozen_failure_attribution",
        "status": "post_qualification_diagnostic_no_caller_change",
        "qualification_passed": qualification["passed"],
        "threshold_repair_performed": False,
        "false_h1_cells": len(false_ids),
        "false_h1_factors": false_factors,
        "false_h1_interpretation": (
            "each false factor is a 21-edge single-base-error bubble repeated "
            "in exactly two independent R2 reads at uniform simulated Q27"
        ),
        "e0_truth_absent_positive_cells": sum(e0_absent.values()),
        "e0_absent_by_geometry_context": {
            f"{geometry}:{context}": count
            for (geometry, context), count in sorted(e0_absent.items())
        },
        "observable_truth_lost_after_pair_count": len(observable_lost),
        "observable_truth_lost_after_pair": observable_lost,
    }


if __name__ == "__main__":
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))
