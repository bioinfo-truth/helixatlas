"""Freeze and run the prospective V21f6b residual-pathlet confirmation."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from helixatlas_path import (
    PathLanguage,
    ResidualPathletDiscoveryConfig,
    apply_constraint_plugins,
    discover_replicated_residual_pathlets,
    integrate_presence_and_identity,
)
from kmer_sphere_v21b_observable_benchmark import (
    CONTRACT as V21B_CONTRACT,
    sha256,
    text_sha256,
)
from kmer_sphere_v21f4n_repeat_generalization import (
    LOCAL_LENGTH,
    PATH_END,
    PATH_START,
    _construct_alternate,
    _opaque_shuffle,
    _simulate_pairs,
)
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f4v_adaptive_history_certificate as v
import kmer_sphere_v21f4w_geometry_blocked_loci as w
import kmer_sphere_v21f5c_cycle_error_likelihood as c


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/94"
PREREG = Path(
    "docs/kmer-sphere-v21f6b-residual-pathlet-confirmation-preregistration.md"
)
CONTRACT = Path(
    "results/kmer_sphere_v21f6b_residual_pathlet_confirmation_contract.json"
)
CONFIRMATION = Path(
    "results/kmer_sphere_v21f6b_residual_pathlet_confirmation.json"
)
CONTRACT_SHA256 = "cfc6a857a66912db6d8d33b1927b1270e06d2163c3ef98705e5d42be55fbe9fb"
SEED = 2026090501
TECHNICAL_SEEDS = (2026090501, 2026090502)
ACCESSIONS = (
    "GCF_025151535.1",
    "GCF_009494875.1",
    "GCF_024330845.1",
    "GCF_024330705.1",
)
SYSTEMATIC_CYCLE_STARTS = (25, 65, 105)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _prior_accessions() -> set[str]:
    output = set()
    for path in Path("results").glob("*contract.json"):
        if path == CONTRACT:
            continue
        payload = json.loads(path.read_text())
        output.update(
            row["accession"]
            for row in payload.get("panel", [])
            if "accession" in row
        )
    return output


def _choose_loci(sequence: str, accession: str) -> list[dict]:
    rng = np.random.default_rng(int.from_bytes(
        hashlib.sha256(f"{SEED}:{accession}:loci".encode()).digest()[:8],
        "big",
    ))
    positions = rng.permutation(np.arange(5000, len(sequence) - 5000, 1291))
    output = []
    occupied = []
    for stratum, motif_bases in (("predicted_high", 6), ("companion", 10)):
        for position in positions:
            start = int(position) - LOCAL_LENGTH // 2
            if any(abs(start - prior) < 3000 for prior in occupied):
                continue
            local = w._eligible_local(sequence, start)
            if local is None:
                continue
            geometry = w._geometry(local, motif_bases)
            if geometry["predicted_high_pressure"] != (
                stratum == "predicted_high"
            ):
                continue
            occupied.append(start)
            motif = local[200 : 200 + motif_bases]
            output.append({
                "locus_id": f"{accession}_v21f6b_{len(output) + 1}",
                "contig_start": start,
                "geometry_stratum": stratum,
                "motif_bases": motif_bases,
                "local_sha256": text_sha256(local),
                "motif_sha256": text_sha256(motif),
                "entrance_sha256": text_sha256(
                    local[PATH_START : PATH_START + 20]
                ),
                "exit_sha256": text_sha256(
                    local[PATH_END - 20 : PATH_END]
                ),
                "geometry": geometry,
            })
            break
        else:
            raise RuntimeError(f"unable to choose {stratum} locus for {accession}")
    return output


def _cell_id(row: dict) -> str:
    values = (
        row["accession"],
        row["locus_id"],
        row["geometry_stratum"],
        row["sample_type"],
        row["technical_seed"],
        row.get("systematic_cycle_start", "none"),
        "v21f6b",
    )
    return ":".join(map(str, values))


def prepare_contract() -> dict:
    overlap = set(ACCESSIONS) & _prior_accessions()
    if overlap:
        raise RuntimeError(f"V21f6b accessions overlap prior contracts: {overlap}")
    available = {
        path.parent.name
        for path in Path("data/ncbi/refseq/bacteria").glob("*/*genomic.fna.gz")
    }
    unused = sorted(available - _prior_accessions())
    selected = sorted(
        unused,
        key=lambda accession: hashlib.sha256(
            f"{SEED}:{accession}:accession".encode()
        ).digest(),
    )[: len(ACCESSIONS)]
    if tuple(selected) != ACCESSIONS:
        raise RuntimeError(f"seeded accession selection changed: {selected}")

    panel = []
    cells = []
    locus_index = 0
    for accession in ACCESSIONS:
        fasta = q._fasta_path(accession)
        sequence = q._load_longest(fasta)
        loci = _choose_loci(sequence, accession)
        panel.append({
            "accession": accession,
            "fasta_path": str(fasta),
            "fasta_sha256": sha256(fasta),
            "longest_contig_sha256": text_sha256(sequence),
            "loci": loci,
        })
        for locus in loci:
            for seed_index, technical_seed in enumerate(TECHNICAL_SEEDS):
                for sample_type in (
                    "two_strain", "no_target", "systematic_error", "chimera"
                ):
                    row = {
                        "accession": accession,
                        "locus_id": locus["locus_id"],
                        "geometry_stratum": locus["geometry_stratum"],
                        "sample_type": sample_type,
                        "insert_mean": 420,
                        "quality_profile": "cycle",
                        "technical_seed": technical_seed,
                    }
                    if sample_type == "two_strain":
                        row.update({
                            "copies": 8,
                            "topology": "interrupted",
                            "alternate_depth": 2.0,
                        })
                    if sample_type == "systematic_error":
                        row["systematic_cycle_start"] = SYSTEMATIC_CYCLE_STARTS[
                            (locus_index * len(TECHNICAL_SEEDS) + seed_index)
                            % len(SYSTEMATIC_CYCLE_STARTS)
                        ]
                    row["cell_id"] = _cell_id(row)
                    cells.append(row)
            locus_index += 1
    cells.sort(key=lambda row: hashlib.sha256(
        f"{SEED}:{row['cell_id']}:order".encode()
    ).digest())
    heldout = [
        row["accession"]
        for row in json.loads(V21B_CONTRACT.read_text())["panel"]
        if row["split"] == "reserved_heldout"
    ]
    config = ResidualPathletDiscoveryConfig(expected_insert_mean=420)
    payload = {
        "schema_version": 1,
        "experiment": "v21f6b_prospective_residual_pathlet_confirmation",
        "status": "frozen_before_read_materialization_and_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seeds": list(TECHNICAL_SEEDS),
        "experimental_unit": "genome by locus; technical seeds are nested",
        "selection_pool": {
            "locally_available_accessions": len(available),
            "prior_contract_accessions": len(_prior_accessions()),
            "unused_accessions": len(unused),
            "selection_rule": "ascending SHA256(seed:accession:accession)",
        },
        "panel": panel,
        "cells": cells,
        "counts": {
            "genomes": len(panel),
            "genome_loci": sum(len(row["loci"]) for row in panel),
            **dict(sorted(Counter(row["sample_type"] for row in cells).items())),
        },
        "fixed_positive": {
            "copies": 8,
            "topology": "interrupted",
            "major_depth": 10.0,
            "alternate_depth": 2.0,
            "insert_mean": 420,
            "quality_profile": "cycle",
        },
        "fixed_controls": {
            "major_depth": 10.0,
            "insert_mean": 420,
            "quality_profile": "cycle",
            "systematic_selected_fragment_fraction": 0.25,
            "systematic_cycle_starts": list(SYSTEMATIC_CYCLE_STARTS),
            "chimera_selected_fragment_fraction": 0.25,
        },
        "fixed_discovery_config": config.__dict__,
        "gates": {
            "minimum_presence_observable_units": 4,
            "minimum_unit_macro_conditional_h1_recovery": 0.50,
            "minimum_prior_h0_rescued": 1,
            "maximum_presence_unobservable_h1": 0,
            "maximum_incompatible_positive_languages": 0,
            "maximum_control_plugins": 0,
            "maximum_control_h1": 0,
            "maximum_unique_identities": 0,
            "maximum_resource_bound_exceeded": 0,
            "maximum_peak_rss_gib": 2.0,
            "deterministic": True,
            "idempotent": True,
            "zero_reference_candidates": True,
        },
        "caller_input_excludes": [
            "truth_sequence",
            "source_label",
            "sample_type",
            "fragment_start",
            "realized_insert",
            "observability",
            "reference_candidate_sequences",
            "permutation_null",
        ],
        "sealed_reserved_heldout_accessions": heldout,
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/residual_pathlets.py": sha256(
                Path("helixatlas_path/residual_pathlets.py")
            ),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
        },
        "stopping_rule": (
            "any failed gate freezes V21f6b without post-outcome repair; "
            "V21g remains sealed"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _load_loci(contract: dict) -> dict[str, tuple[str, int]]:
    output = {}
    for panel in contract["panel"]:
        fasta = Path(panel["fasta_path"])
        if sha256(fasta) != panel["fasta_sha256"]:
            raise RuntimeError(f"FASTA changed: {panel['accession']}")
        sequence = q._load_longest(fasta)
        if text_sha256(sequence) != panel["longest_contig_sha256"]:
            raise RuntimeError(f"longest contig changed: {panel['accession']}")
        for locus in panel["loci"]:
            local = sequence[
                locus["contig_start"] : locus["contig_start"] + LOCAL_LENGTH
            ]
            if text_sha256(local) != locus["local_sha256"]:
                raise RuntimeError(f"locus changed: {locus['locus_id']}")
            output[locus["locus_id"]] = (local, locus["motif_bases"])
    return output


def _materialize(row: dict, local: str, motif_bases: int):
    cell_seed = int.from_bytes(hashlib.sha256(
        f"{SEED}:{row['cell_id']}:reads".encode()
    ).digest()[:8], "big")
    rng = np.random.default_rng(cell_seed)
    pairs = _simulate_pairs(local, 10.0, 420, "cycle", rng, "major")
    alternate = None
    if row["sample_type"] == "two_strain":
        alternate, _ = _construct_alternate(
            local, motif_bases, row["copies"], row["topology"]
        )
        pairs += _simulate_pairs(
            alternate, row["alternate_depth"], 420, "cycle", rng, "alternate"
        )
    pairs = _opaque_shuffle(pairs, rng)
    if row["sample_type"] == "systematic_error":
        pairs = c._systematic_cycle_errors(
            pairs, rng, row["systematic_cycle_start"]
        )
    elif row["sample_type"] == "chimera":
        pairs = q._heterogeneous_chimeras(pairs, rng)
    return pairs, alternate


def _conditional_identity(languages: list[PathLanguage]) -> dict:
    classes = []
    for language in languages:
        classes.extend(language.to_conditional_identity().get("classes", []))
    return {
        "status": "conditional_identity" if classes else "h1_geometry_unresolved",
        "reason": "v21f6b_residual_pathlet_languages",
        "classes": classes,
        "reference_candidate_count": 0,
    }


def _unit_macro(rows: list[dict]) -> dict:
    grouped = defaultdict(list)
    for row in rows:
        if row["sample_type"] == "two_strain":
            grouped[(row["accession"], row["locus_id"], row["geometry_stratum"])].append(row)
    units = []
    for (accession, locus_id, stratum), values in sorted(grouped.items()):
        observable = [row for row in values if row["presence_observable"]]
        units.append({
            "accession": accession,
            "locus_id": locus_id,
            "geometry_stratum": stratum,
            "technical_cells": len(values),
            "presence_observable_cells": len(observable),
            "conditional_h1_recovery": (
                sum(row["call_status"] == "h1_conditional_path" for row in observable)
                / len(observable) if observable else None
            ),
        })
    evaluable = [row for row in units if row["presence_observable_cells"]]
    by_stratum = {}
    for stratum in ("predicted_high", "companion"):
        selected = [
            row for row in evaluable if row["geometry_stratum"] == stratum
        ]
        by_stratum[stratum] = {
            "evaluable_units": len(selected),
            "unit_macro_conditional_h1_recovery": (
                sum(row["conditional_h1_recovery"] for row in selected)
                / len(selected) if selected else None
            ),
        }
    return {
        "units": units,
        "evaluable_units": len(evaluable),
        "unit_macro_conditional_h1_recovery": (
            sum(row["conditional_h1_recovery"] for row in evaluable)
            / len(evaluable) if evaluable else 0.0
        ),
        "by_geometry_stratum": by_stratum,
    }


def run_confirmation() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("V21f6b contract hash changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source artifact changed: {path}")
    loci = _load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = _materialize(source, local, motif_bases)
        discovery = discover_replicated_residual_pathlets(
            pairs,
            local,
            PATH_START,
            PATH_END,
            ResidualPathletDiscoveryConfig(expected_insert_mean=420),
            f"v21f6b:{q._pairs_sha256(pairs)[:16]}",
        )
        reversed_discovery = discover_replicated_residual_pathlets(
            list(reversed(pairs)),
            local,
            PATH_START,
            PATH_END,
            ResidualPathletDiscoveryConfig(expected_insert_mean=420),
            f"v21f6b:{q._pairs_sha256(pairs)[:16]}",
        )
        languages = []
        idempotent = True
        for plugin in discovery.plugins:
            initial = PathLanguage.unconstrained(
                PATH_END - PATH_START, 20, 20
            )
            language, _ = apply_constraint_plugins(initial, (plugin,))
            replayed, results = apply_constraint_plugins(language, (plugin,))
            idempotent &= (
                language.membership_sha256 == replayed.membership_sha256
                and not results[0].membership_changed
            )
            languages.append(language)
        conditional = _conditional_identity(languages)
        call = integrate_presence_and_identity(
            {
                "status": "h1_added" if languages else "h0_sufficient",
                "reference_candidate_count": 0,
            },
            {
                "status": "linkage_insufficient_abstention",
                "reference_candidate_count": 0,
            },
            conditional if languages else None,
        )
        prior = v._run_stage(pairs, local, 420, histories=3)
        truth = alternate[PATH_START:PATH_END] if alternate else None
        evidence = (
            v._truth_evidence(pairs, local, truth, 420) if truth else None
        )
        compatible = (
            [language.accepts(truth) for language in languages]
            if truth else []
        )
        rows.append({
            **source,
            "pair_count": len(pairs),
            "pair_multiset_sha256": q._pairs_sha256(pairs),
            "presence_observable": (
                evidence["presence_observable"] if evidence else None
            ),
            "path_observable": evidence["path_observable"] if evidence else None,
            "prior_presence_status": prior["artifact_presence_status"],
            "prior_presence_reason": prior["artifact_presence_reason"],
            "discovery": discovery.audit,
            "input_order_deterministic": (
                discovery.audit == reversed_discovery.audit
                and discovery.plugins == reversed_discovery.plugins
            ),
            "plugin_application_idempotent": idempotent,
            "language_count": len(languages),
            "truth_compatible_languages": sum(compatible),
            "all_languages_truth_compatible": (
                all(compatible) if compatible else None
            ),
            "fixed_internal_positions": [
                language.to_conditional_identity()["classes"][0][
                    "fixed_internal_position_count"
                ]
                for language in languages
            ],
            "call_status": call["call_status"],
            "h1_emitted": call["h1_emitted"],
            "unique_identity_emitted": call["unique_identity_emitted"],
            "reference_candidate_count": call["reference_candidate_count"],
        })

    positive = [row for row in rows if row["sample_type"] == "two_strain"]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    observable = [row for row in positive if row["presence_observable"]]
    emitted = [row for row in positive if row["language_count"]]
    prior_h0 = [
        row for row in observable if row["prior_presence_status"] == "h0_sufficient"
    ]
    macro = _unit_macro(rows)
    summary = {
        "cells": len(rows),
        "positive_cells": len(positive),
        "control_cells": len(controls),
        "presence_observable_positive_cells": len(observable),
        "positive_conditional_h1": sum(
            row["call_status"] == "h1_conditional_path" for row in positive
        ),
        "positive_languages": sum(row["language_count"] for row in positive),
        "incompatible_positive_languages": sum(
            row["language_count"] - row["truth_compatible_languages"]
            for row in positive
        ),
        "presence_unobservable_h1": sum(
            not row["presence_observable"] and row["h1_emitted"]
            for row in positive
        ),
        "prior_h0_presence_observable": len(prior_h0),
        "prior_h0_rescued": sum(row["h1_emitted"] for row in prior_h0),
        "control_plugins": sum(row["language_count"] for row in controls),
        "control_h1": sum(row["h1_emitted"] for row in controls),
        "unique_identities": sum(row["unique_identity_emitted"] for row in rows),
        "resource_bound_exceeded": sum(
            row["discovery"]["status"] == "resource_bound_exceeded"
            for row in rows
        ),
        "reference_candidate_count": sum(
            row["reference_candidate_count"] for row in rows
        ),
        "peak_rss_gib": _peak_rss_gib(),
        **{key: value for key, value in macro.items() if key != "units"},
    }
    gates = contract["gates"]
    checks = {
        "presence_observable_unit_gate": (
            summary["evaluable_units"] >= gates["minimum_presence_observable_units"]
        ),
        "unit_macro_recovery_gate": (
            summary["unit_macro_conditional_h1_recovery"]
            >= gates["minimum_unit_macro_conditional_h1_recovery"]
        ),
        "all_positive_languages_truth_compatible": (
            summary["incompatible_positive_languages"]
            <= gates["maximum_incompatible_positive_languages"]
        ),
        "target_mechanism_exercised": (
            summary["prior_h0_rescued"] >= gates["minimum_prior_h0_rescued"]
        ),
        "no_presence_unobservable_h1": (
            summary["presence_unobservable_h1"]
            <= gates["maximum_presence_unobservable_h1"]
        ),
        "no_control_plugin": (
            summary["control_plugins"] <= gates["maximum_control_plugins"]
        ),
        "no_control_h1": summary["control_h1"] <= gates["maximum_control_h1"],
        "no_unique_identity": (
            summary["unique_identities"] <= gates["maximum_unique_identities"]
        ),
        "deterministic": all(row["input_order_deterministic"] for row in rows),
        "idempotent": all(row["plugin_application_idempotent"] for row in rows),
        "no_resource_bound": (
            summary["resource_bound_exceeded"]
            <= gates["maximum_resource_bound_exceeded"]
        ),
        "rss_within_bound": summary["peak_rss_gib"] < gates["maximum_peak_rss_gib"],
        "zero_reference_candidates": (
            summary["reference_candidate_count"] == 0
        ),
    }
    payload = {
        "schema_version": 1,
        "experiment": "v21f6b_prospective_residual_pathlet_confirmation",
        "status": "prospective_frozen_confirmation",
        "issue": ISSUE,
        "contract_sha256": CONTRACT_SHA256,
        "summary": summary,
        "unit_rows": macro["units"],
        "checks": checks,
        "passed": all(checks.values()),
        "rows": rows,
        "sealed_boundary": "V21g reserved heldout accessions were not opened",
    }
    CONFIRMATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    payload = prepare_contract() if args.prepare_contract else run_confirmation()
    print(json.dumps({
        "passed": payload.get("passed"),
        "status": payload["status"],
        "counts": payload.get("counts"),
        "summary": payload.get("summary"),
        "checks": payload.get("checks"),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
