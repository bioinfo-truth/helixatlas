"""Freeze and run the one-time V21k ANI-cluster-disjoint qualification."""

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
from kmer_sphere_v21b_observable_benchmark import (
    load_longest,
    mutate,
    sha256,
    text_sha256,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/110"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21k-genome-disjoint-qualification-preregistration.md"
)
SELECTION_AUDIT = Path("results/kmer_sphere_v21k_selection_audit.json")
SOURCE_CONTRACT = Path(
    "results/kmer_sphere_v21k_genome_disjoint_source_contract.json"
)
CONTRACT = Path("results/kmer_sphere_v21k_genome_disjoint_qualification_contract.json")
RESULT = Path("results/kmer_sphere_v21k_genome_disjoint_qualification.json")
V21J5_CONTRACT = Path("results/kmer_sphere_v21j5_suffix_oracle_contract.json")
V21J5_RESULT = Path("results/kmer_sphere_v21j5_suffix_oracle_development.json")
SEED = 2026081920
LOCAL_LENGTH = 600
CONTEXTS = ("substitution", "tandem_repeat", "donor_segment")
CANDIDATES = (
    {
        "accession": "GCF_000005845.2",
        "organism": "Escherichia coli str. K-12 substr. MG1655",
        "species_taxid": 562,
        "fasta_path": "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz",
    },
    {
        "accession": "GCF_000006765.1",
        "organism": "Pseudomonas aeruginosa PAO1",
        "species_taxid": 287,
        "fasta_path": "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000006765.1/GCF_000006765.1_ASM676v1_genomic.fna.gz",
    },
    {
        "accession": "GCF_000006945.2",
        "organism": "Salmonella enterica subsp. enterica serovar Typhimurium str. LT2",
        "species_taxid": 28901,
        "fasta_path": "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000006945.2/GCF_000006945.2_ASM694v2_genomic.fna.gz",
    },
    {
        "accession": "GCF_000009045.1",
        "organism": "Bacillus subtilis subsp. subtilis str. 168",
        "species_taxid": 1423,
        "fasta_path": "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000009045.1/GCF_000009045.1_ASM904v1_genomic.fna.gz",
    },
    {
        "accession": "GCF_000013425.1",
        "organism": "Staphylococcus aureus subsp. aureus NCTC 8325",
        "species_taxid": 1280,
        "fasta_path": "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000013425.1/GCF_000013425.1_ASM1342v1_genomic.fna.gz",
    },
    {
        "accession": "GCF_000240185.1",
        "organism": "Klebsiella pneumoniae subsp. pneumoniae HS11286",
        "species_taxid": 573,
        "fasta_path": "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000240185.1/GCF_000240185.1_ASM24018v2_genomic.fna.gz",
    },
)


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
    sequences = {
        row["accession"]: load_longest(Path(row["fasta_path"]))
        for row in CANDIDATES
    }
    panel = []
    accessions = [row["accession"] for row in CANDIDATES]
    for row in CANDIDATES:
        accession = row["accession"]
        donor_accession = accessions[(accessions.index(accession) + 3) % len(accessions)]
        loci = _choose_loci(sequences[accession], accession, sequences[donor_accession])
        for locus in loci:
            if locus["context"] == "donor_segment":
                locus["donor_accession"] = donor_accession
        path = Path(row["fasta_path"])
        panel.append(
            {
                **row,
                "split": "development",
                "fasta_sha256": sha256(path),
                "longest_contig_sha256": text_sha256(sequences[accession]),
                "loci": loci,
            }
        )
    payload = {
        "schema_version": 1,
        "experiment": "v21k_ani_cluster_disjoint_source_panel",
        "status": "frozen_before_qualification_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "source genome",
        "selection_audit_sha256": sha256(SELECTION_AUDIT),
        "selection_checks": selection["checks"],
        "panel": panel,
        "parameters": {
            "kmer": 21,
            "local_length": LOCAL_LENGTH,
            "truth_path_start": 250,
            "truth_path_end": 350,
        },
    }
    SOURCE_CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def prepare_contract() -> dict:
    selection = json.loads(SELECTION_AUDIT.read_text())
    baseline_contract = json.loads(V21J5_CONTRACT.read_text())
    baseline = json.loads(V21J5_RESULT.read_text())
    if not selection["passed"] or not baseline["passed"]:
        raise RuntimeError("V21k selection or V21j5 baseline boundary failed")
    source = _prepare_source(selection)
    gates = copy.deepcopy(baseline_contract["gates"])
    gates["maximum_pairing_p_value"] = 0.05
    payload = {
        "schema_version": 1,
        "experiment": "v21k_ani_cluster_disjoint_qualification",
        "issue": ISSUE,
        "status": "frozen_before_qualification_outcomes",
        "inference_class": "one_time_synthetic_ani_cluster_disjoint_qualification",
        "outcome_visibility": {
            "v21j5_development_seen": True,
            "v21k_selection_metadata_seen": True,
            "v21k_caller_outcomes_seen": False,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": True,
        },
        "experimental_unit": "source genome",
        "nesting": "locus/context, geometry, sample type, and arm are nested within genome",
        "within_cell_control": "correct versus deterministic half-rotation of complete R2 records",
        "blocking": ["source genome", "context", "library geometry", "sample type"],
        "technical_seed": SEED,
        "development_accessions": [row["accession"] for row in source["panel"]],
        "reserved_heldout_accessions": selection["historical_accessions"],
        "geometries": baseline_contract["geometries"],
        "contexts": baseline_contract["contexts"],
        "sample_types": baseline_contract["sample_types"],
        "path_carrier": baseline_contract["path_carrier"],
        "caller": baseline_contract["caller"],
        "selection": {
            "history_commit": selection["history_commit"],
            "historical_accession_count": selection["historical_accession_count"],
            "ani_cluster_threshold": selection["ani_cluster_threshold"],
            "maximum_nonself_candidate_pair_ani": selection[
                "maximum_nonself_candidate_pair_ani"
            ],
            "checks": selection["checks"],
        },
        "gates": gates,
        "source_artifact_sha256": {
            "helixatlas_path/resolution_equivalence.py": sha256(
                Path("helixatlas_path/resolution_equivalence.py")
            ),
            "helixatlas_path/sphere_evidence.py": sha256(
                Path("helixatlas_path/sphere_evidence.py")
            ),
            "helixatlas_path/sphere_automaton.py": sha256(
                Path("helixatlas_path/sphere_automaton.py")
            ),
            "kmer_sphere_v21j3_full_development.py": sha256(
                Path("kmer_sphere_v21j3_full_development.py")
            ),
            "kmer_sphere_v21k_genome_disjoint_qualification.py": sha256(
                Path("kmer_sphere_v21k_genome_disjoint_qualification.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(SELECTION_AUDIT): sha256(SELECTION_AUDIT),
            str(SOURCE_CONTRACT): sha256(SOURCE_CONTRACT),
            str(V21J5_CONTRACT): sha256(V21J5_CONTRACT),
            str(V21J5_RESULT): sha256(V21J5_RESULT),
            str(f3.CONTRACT): sha256(f3.CONTRACT),
        },
        "caller_input_excludes": baseline_contract["caller_input_excludes"],
        "stopping_rule": (
            "run once and publish every failed gate without changing the panel, "
            "caller, thresholds, seeds, or exclusions"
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
    p_value = sum(value >= observed - 1e-12 for value in permutations) / max(
        1, len(permutations)
    )
    return {
        "genome_differences": differences,
        "observed_genome_macro_difference": observed,
        "one_sided_exact_cluster_sign_flip_p": p_value,
        "permutation_count": len(permutations),
    }


def _local_scaling(rows: list[dict]) -> dict:
    output = {}
    for field in ("accession", "context", "geometry"):
        grouped = defaultdict(list)
        for row in rows:
            grouped[row[field]].append(row)
        output[field] = {
            name: {
                "arms": len(group),
                "maximum_visited_filter_states": max(
                    row["visited_filter_states"] for row in group
                ),
                "maximum_stored_state_count": max(
                    row["stored_state_count"] for row in group
                ),
                "maximum_peak_path_frontier_states": max(
                    row["peak_path_frontier_states"] for row in group
                ),
            }
            for name, group in sorted(grouped.items())
        }
    return output


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    original_contract = v21j3.CONTRACT
    original_source = v21j3.v21i.V21B
    try:
        v21j3.CONTRACT = CONTRACT
        v21j3.v21i.V21B = SOURCE_CONTRACT
        payload = v21j3.run()
    finally:
        v21j3.CONTRACT = original_contract
        v21j3.v21i.V21B = original_source

    narrow_test = _paired_cluster_test(payload["rows"], "gapped_narrow")
    wide_test = _paired_cluster_test(payload["rows"], "gapped_wide")
    payload["summary"].update(
        {
            "narrow_pairing_test": narrow_test,
            "wide_pairing_test": wide_test,
            "local_state_scaling": _local_scaling(payload["rows"]),
        }
    )
    candidate_accessions = set(contract["development_accessions"])
    observed_accessions = {row["accession"] for row in payload["rows"]}
    payload["checks"].update(
        {
            "selection_audit_passed": all(contract["selection"]["checks"].values()),
            "qualification_accessions_exact": observed_accessions
            == candidate_accessions,
            "qualification_panel_shape": payload["summary"]["cells"] == 72
            and payload["summary"]["rows"] == 144,
            "narrow_pairing_significance": narrow_test[
                "one_sided_exact_cluster_sign_flip_p"
            ]
            <= contract["gates"]["maximum_pairing_p_value"],
        }
    )
    payload.update(
        {
            "status": "one_time_ani_cluster_disjoint_qualification_complete",
            "inference_class": contract["inference_class"],
            "qualification_panel_opened": True,
            "prior_heldout_reused": False,
            "threshold_repair_performed": False,
            "passed": all(payload["checks"].values()),
        }
    )
    payload["decision"] = (
        "v21j5_synthetic_genome_disjoint_qualified"
        if payload["passed"]
        else "publish_v21k_boundary_and_retain_v21i3_qualified_baseline"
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
