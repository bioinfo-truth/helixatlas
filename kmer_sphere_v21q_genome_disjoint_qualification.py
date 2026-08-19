"""Freeze and run the V21q genome-disjoint cover-merge qualification."""

from __future__ import annotations

import argparse
import copy
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import kmer_sphere_v21f3_pair_constraints as f3
import kmer_sphere_v21j3_full_development as v21j3
import kmer_sphere_v21p_cover_merge_development as v21p
from kmer_sphere_v21b_observable_benchmark import (
    load_longest,
    mutate,
    sha256,
    text_sha256,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/117"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21q-genome-disjoint-qualification-preregistration.md"
)
SELECTION_AUDIT = Path("results/kmer_sphere_v21q_selection_audit.json")
SOURCE_CONTRACT = Path(
    "results/kmer_sphere_v21q_genome_disjoint_source_contract.json"
)
CONTRACT = Path(
    "results/kmer_sphere_v21q_genome_disjoint_qualification_contract.json"
)
RESULT = Path("results/kmer_sphere_v21q_genome_disjoint_qualification.json")
SEED = 2026082001
LOCAL_LENGTH = 600
CONTEXTS = ("substitution", "tandem_repeat", "donor_segment")


def _stable_seed(*values: object) -> int:
    encoded = ":".join(map(str, values)).encode()
    return int.from_bytes(hashlib.sha256(encoded).digest()[:8], "big")


def _choose_loci(sequence: str, accession: str, donor_sequence: str) -> list[dict]:
    rng = np.random.default_rng(_stable_seed(SEED, accession, "locus-selection"))
    output = []
    candidates = rng.permutation(np.arange(2000, len(sequence) - 2000, 997))
    for position in candidates:
        if len(output) == len(CONTEXTS):
            break
        start = int(position) - LOCAL_LENGTH // 2
        local = sequence[start : start + LOCAL_LENGTH]
        if len(local) != LOCAL_LENGTH or set(local) - set("ACGT"):
            continue
        entrance, exit_node = local[250:270], local[330:350]
        if sequence.count(entrance) != 1 or sequence.count(exit_node) != 1:
            continue
        if any(abs(start - row["contig_start"]) < 2000 for row in output):
            continue
        context = CONTEXTS[len(output)]
        donor_start = 1000 + (int(position) % (len(donor_sequence) - 2050))
        donor = (
            donor_sequence[donor_start : donor_start + 50]
            if context == "donor_segment"
            else None
        )
        if donor is not None and set(donor) - set("ACGT"):
            continue
        alternate, transform = mutate(local, context, donor)
        output.append(
            {
                "locus_id": f"{accession}_{context}",
                "context": context,
                "contig_start": start,
                "local_length": LOCAL_LENGTH,
                "local_sha256": text_sha256(local),
                "alternate_sha256": text_sha256(alternate),
                "entrance_node": entrance,
                "exit_node": exit_node,
                "truth_path_sha256": text_sha256(alternate[250:350]),
                "transform": transform,
            }
        )
    if len(output) != len(CONTEXTS):
        raise RuntimeError(f"could not freeze three loci for {accession}")
    return output


def _prepare_source(selection: dict) -> dict:
    candidates = selection["candidate_rows"]
    sequences = {
        row["accession"]: load_longest(Path(row["fasta_path"]))
        for row in candidates
    }
    accessions = [row["accession"] for row in candidates]
    panel = []
    for row in candidates:
        accession = row["accession"]
        donor_accession = accessions[(accessions.index(accession) + 3) % len(accessions)]
        loci = _choose_loci(sequences[accession], accession, sequences[donor_accession])
        for locus in loci:
            if locus["context"] == "donor_segment":
                locus["donor_accession"] = donor_accession
        path = Path(row["fasta_path"])
        panel.append(
            {
                "accession": accession,
                "organism": row["organism"],
                "species_taxid": row["species_taxid"],
                "biosample": row["biosample"],
                "fasta_path": str(path),
                # Historical loaders use this internal compatibility label;
                # qualification status is carried by the outer contract.
                "split": "development",
                "fasta_sha256": sha256(path),
                "longest_contig_sha256": text_sha256(sequences[accession]),
                "loci": loci,
            }
        )
    checks = {
        "exact_six_genomes": len(panel) == 6,
        "exact_three_contexts_per_genome": all(
            {row["context"] for row in genome["loci"]} == set(CONTEXTS)
            for genome in panel
        ),
        "all_loci_have_unique_anchors": all(
            sequences[genome["accession"]].count(locus["entrance_node"]) == 1
            and sequences[genome["accession"]].count(locus["exit_node"]) == 1
            for genome in panel
            for locus in genome["loci"]
        ),
        "all_loci_are_acgt": all(
            not (
                set(
                    sequences[genome["accession"]][
                        locus["contig_start"] : locus["contig_start"] + LOCAL_LENGTH
                    ]
                )
                - set("ACGT")
            )
            for genome in panel
            for locus in genome["loci"]
        ),
    }
    payload = {
        "schema_version": 1,
        "experiment": "v21q_genome_disjoint_source_panel",
        "issue": ISSUE,
        "status": "frozen_before_qualification_outcomes",
        "seed": SEED,
        "experimental_unit": "source genome",
        "selection_audit_sha256": sha256(SELECTION_AUDIT),
        "selection_checks": selection["checks"],
        "source_checks": checks,
        "panel": panel,
        "parameters": {
            "kmer": 21,
            "local_length": LOCAL_LENGTH,
            "truth_path_start": 250,
            "truth_path_end": 350,
        },
    }
    if not all(checks.values()):
        raise RuntimeError("V21q source panel audit failed")
    SOURCE_CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def prepare_contract() -> dict:
    selection = json.loads(SELECTION_AUDIT.read_text())
    development = json.loads(v21p.RESULT.read_text())
    prior = json.loads(v21p.CONTRACT.read_text())
    if not selection["passed"] or not development["passed"]:
        raise RuntimeError("V21p/V21q selection boundary drift")
    source = _prepare_source(selection)
    payload = {
        **{
            key: prior[key]
            for key in (
                "experimental_unit",
                "nesting",
                "within_cell_control",
                "geometries",
                "contexts",
                "sample_types",
                "path_carrier",
                "extraction_config",
                "merge_semantics",
            )
        },
        "schema_version": 1,
        "experiment": "v21q_cover_merge_genome_disjoint_qualification",
        "issue": ISSUE,
        "status": "frozen_before_qualification_outcomes",
        "inference_class": "one_time_synthetic_ani_cluster_disjoint_qualification",
        "outcome_visibility": {
            "v21p_development_seen": True,
            "v21q_selection_metadata_seen": True,
            "v21q_caller_outcomes_seen": False,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": True,
        },
        "technical_seed": SEED,
        "blocking": ["source genome", "context", "library geometry", "sample type"],
        "development_accessions": [row["accession"] for row in source["panel"]],
        "reserved_heldout_accessions": selection["historical_accessions"],
        "baseline": {
            "decision_sha256": development["summary"]["path_decision_sha256"],
            "narrow": {"correct_recovery": 0.60, "delta": 0.20},
            "wide": {"correct_recovery": 0.55, "delta": 0.10},
            "recovered_arm_ids": [],
            "row_count": 144,
        },
        "selection": {
            "history_commit": selection["history_commit"],
            "historical_accession_count": selection["historical_accession_count"],
            "ani_cluster_threshold": selection["ani_cluster_threshold"],
            "maximum_candidate_to_history_ani": selection[
                "maximum_candidate_to_history_ani"
            ],
            "maximum_nonself_candidate_pair_ani": selection[
                "maximum_nonself_candidate_pair_ani"
            ],
            "checks": selection["checks"],
        },
        "gates": {
            **prior["gates"],
            "minimum_e0_truth_observable_cells": 24,
            "minimum_narrow_correct_recovery": 0.60,
            "minimum_wide_correct_recovery": 0.55,
            "minimum_narrow_pairing_delta": 0.20,
            "minimum_wide_pairing_delta": 0.10,
            "minimum_observable_correct_recovery": 0.90,
            "minimum_genome_e0_observable_cells": 2,
            "minimum_genome_correct_recovery": 1 / 3,
            "maximum_pairing_p_value": 0.05,
        },
        "source_artifact_sha256": {
            "helixatlas_path/bubble_presence.py": sha256(
                Path("helixatlas_path/bubble_presence.py")
            ),
            "helixatlas_path/sphere_bubble_extraction.py": sha256(
                Path("helixatlas_path/sphere_bubble_extraction.py")
            ),
            "helixatlas_path/sphere_joint_denoise.py": sha256(
                Path("helixatlas_path/sphere_joint_denoise.py")
            ),
            "helixatlas_path/resolution_equivalence.py": sha256(
                Path("helixatlas_path/resolution_equivalence.py")
            ),
            "kmer_sphere_v21n_joint_bubble_full_development.py": sha256(
                Path("kmer_sphere_v21n_joint_bubble_full_development.py")
            ),
            "kmer_sphere_v21p_cover_merge_development.py": sha256(
                Path("kmer_sphere_v21p_cover_merge_development.py")
            ),
            "kmer_sphere_v21q_genome_disjoint_qualification.py": sha256(
                Path("kmer_sphere_v21q_genome_disjoint_qualification.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(SELECTION_AUDIT): sha256(SELECTION_AUDIT),
            str(SOURCE_CONTRACT): sha256(SOURCE_CONTRACT),
            str(v21p.CONTRACT): sha256(v21p.CONTRACT),
            str(v21p.RESULT): sha256(v21p.RESULT),
            str(f3.CONTRACT): sha256(f3.CONTRACT),
        },
        "stopping_rule": (
            "open once and publish every failed gate without changing loci, seeds, "
            "thresholds, caller code, or exclusions"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _paired_cluster_test(rows: list[dict], geometry: str) -> dict:
    selected = [
        row
        for row in rows
        if row["geometry"] == geometry and row["sample_type"] == "two_strain"
    ]
    by_cell = defaultdict(dict)
    for row in selected:
        by_cell[row["cell_id"]][row["arm"]] = row
    grouped = defaultdict(list)
    for arms in by_cell.values():
        grouped[arms["correct"]["accession"]].append(
            float(arms["correct"]["recovered"])
            - float(arms["broken"]["recovered"])
        )
    differences = {
        accession: float(np.mean(values))
        for accession, values in sorted(grouped.items())
    }
    values = list(differences.values())
    observed = float(np.mean(values)) if values else 0.0
    permutations = [
        float(np.mean([sign * value for sign, value in zip(signs, values, strict=True)]))
        for signs in itertools.product((-1.0, 1.0), repeat=len(values))
    ]
    return {
        "genome_differences": differences,
        "observed_genome_macro_difference": observed,
        "one_sided_exact_cluster_sign_flip_p": sum(
            value >= observed - 1e-12 for value in permutations
        )
        / max(1, len(permutations)),
        "permutation_count": len(permutations),
    }


def _genome_summary(rows: list[dict]) -> dict:
    output = {}
    for accession in sorted({row["accession"] for row in rows}):
        selected = [
            row
            for row in rows
            if row["accession"] == accession
            and row["sample_type"] == "two_strain"
            and row["arm"] == "correct"
        ]
        output[accession] = {
            "positive_cells": len(selected),
            "e0_truth_observable_cells": sum(
                bool(row["e0_truth_accepted"]) for row in selected
            ),
            "correct_recovery": sum(bool(row["recovered"]) for row in selected)
            / max(1, len(selected)),
        }
    return output


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    original_contract = v21p.CONTRACT
    original_issue = v21p.ISSUE
    original_source = v21j3.v21i.V21B
    try:
        v21p.CONTRACT = CONTRACT
        v21p.ISSUE = ISSUE
        v21j3.v21i.V21B = SOURCE_CONTRACT
        payload = v21p.run()
    finally:
        v21p.CONTRACT = original_contract
        v21p.ISSUE = original_issue
        v21j3.v21i.V21B = original_source

    for name in (
        "path_decision_equivalence",
        "baseline_recovery_nonregression",
        "no_new_path_recovery",
        "narrow_correct_recovery_nonregression",
        "wide_correct_recovery_nonregression",
        "narrow_pairing_delta_nonregression",
        "wide_pairing_delta_nonregression",
        "neutral_multiexplanation_exercised",
    ):
        payload["checks"].pop(name, None)
    narrow = payload["summary"]["narrow"]
    wide = payload["summary"]["wide"]
    genome_summary = _genome_summary(payload["rows"])
    narrow_test = _paired_cluster_test(payload["rows"], "gapped_narrow")
    wide_test = _paired_cluster_test(payload["rows"], "gapped_wide")
    gates = contract["gates"]
    observed_accessions = {row["accession"] for row in payload["rows"]}
    expected_accessions = set(contract["development_accessions"])
    e0_observable = (
        narrow["e0_truth_observable_cells"] + wide["e0_truth_observable_cells"]
    )
    payload["checks"].update(
        {
            "selection_audit_passed": all(contract["selection"]["checks"].values()),
            "qualification_accessions_exact": observed_accessions
            == expected_accessions,
            "qualification_panel_shape": payload["summary"]["cells"] == 72
            and payload["summary"]["rows"] == 144,
            "e0_truth_breadth": e0_observable
            >= gates["minimum_e0_truth_observable_cells"],
            "narrow_correct_recovery": narrow["correct_recovery"]
            >= gates["minimum_narrow_correct_recovery"],
            "wide_correct_recovery": wide["correct_recovery"]
            >= gates["minimum_wide_correct_recovery"],
            "narrow_pairing_delta": narrow["delta"]
            >= gates["minimum_narrow_pairing_delta"],
            "wide_pairing_delta": wide["delta"]
            >= gates["minimum_wide_pairing_delta"],
            "narrow_observable_recovery": narrow["observable_correct_recovery"]
            >= gates["minimum_observable_correct_recovery"],
            "wide_observable_recovery": wide["observable_correct_recovery"]
            >= gates["minimum_observable_correct_recovery"],
            "minimum_genome_e0_breadth": all(
                row["e0_truth_observable_cells"]
                >= gates["minimum_genome_e0_observable_cells"]
                for row in genome_summary.values()
            ),
            "minimum_genome_correct_recovery": all(
                row["correct_recovery"]
                >= gates["minimum_genome_correct_recovery"]
                for row in genome_summary.values()
            ),
            "narrow_pairing_significance": narrow_test[
                "one_sided_exact_cluster_sign_flip_p"
            ]
            <= gates["maximum_pairing_p_value"],
            "wide_pairing_significance": wide_test[
                "one_sided_exact_cluster_sign_flip_p"
            ]
            <= gates["maximum_pairing_p_value"],
            "neutral_accounting_consistent": payload["summary"][
                "neutral_abstention_overlap_count"
            ]
            == 0,
        }
    )
    payload["summary"].update(
        {
            "e0_truth_observable_cells": e0_observable,
            "genome_summary": genome_summary,
            "narrow_pairing_test": narrow_test,
            "wide_pairing_test": wide_test,
        }
    )
    payload.update(
        {
            "status": "one_time_genome_disjoint_qualification_complete",
            "inference_class": contract["inference_class"],
            "qualification_panel_opened": True,
            "prior_heldout_reused": False,
            "threshold_repair_performed": False,
            "passed": all(payload["checks"].values()),
        }
    )
    payload["decision"] = (
        "v21p_cover_merge_genome_disjoint_qualified"
        if payload["passed"]
        else "publish_v21q_boundary_and_stop_for_discussion"
    )
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    payload = prepare_contract() if args.prepare_contract else run()
    if not args.prepare_contract:
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
