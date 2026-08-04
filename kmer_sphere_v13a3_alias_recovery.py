#!/usr/bin/env python3
"""Resolve unique run-strain to assembly aliases for new HDE06 data."""

from __future__ import annotations

import argparse
import json
import unicodedata
import re
from datetime import datetime, timezone
from pathlib import Path

from kmer_sphere_v13a2_data_recovery import (
    ROOT,
    V7,
    V12B,
    V13_RAW,
    RAW as V13A2_RAW,
    RESOLUTION as V13A2_RESOLUTION,
    RESULT as V13A2_RESULT,
    classify_distances,
    read_gzip_json,
    read_json,
    sha256_path,
    write_json,
    _ranking,
)


RESULTS = ROOT / "results"
PREREG = ROOT / "docs/kmer-sphere-v13a3-alias-recovery-preregistration.md"
CONTRACT = RESULTS / "kmer_sphere_v13a3_alias_contract.json"
RESULT = RESULTS / "kmer_sphere_v13a3_alias_recovery.json"


def normalize(value: str | None) -> str:
    text = unicodedata.normalize("NFKC", value or "").casefold()
    return re.sub(r"[^a-z0-9]+", "", text)


def build_contract() -> dict:
    raw = read_gzip_json(V13_RAW)
    resolution = read_json(V13A2_RESOLUTION)
    exact_runs = {row["run"]["run_accession"]
                  for row in resolution["exact_run_assembly_candidates"]}
    excluded = {row["run_accession"] for row in read_json(V12B)["sources"]}
    unresolved = sorted(row["run_accession"] for row in raw["rows"]
                        if row["run_accession"] not in exact_runs
                        and row["run_accession"] not in excluded)
    return {
        "schema_version": 1,
        "experiment": "kmer_sphere_v13a3_exhaustive_assembly_alias_recovery",
        "status": "frozen_before_alias_mapping",
        "frozen_at_utc": datetime.now(timezone.utc).isoformat(),
        "preregistration": str(PREREG.relative_to(ROOT)),
        "source_artifacts": {str(path.relative_to(ROOT)): sha256_path(path) for path in
                             (V7, V12B, V13_RAW, V13A2_RAW,
                              V13A2_RESOLUTION, V13A2_RESULT)},
        "run_universe": {"unresolved_new_run_count": len(unresolved),
                         "run_accessions": unresolved},
        "assembly_universe": {
            "source": str(V13A2_RAW.relative_to(ROOT)),
            "ncbi_report_count": read_gzip_json(V13A2_RAW)["ncbi"]["retrieved"],
            "minimum_genome_bp": 3_000_000, "maximum_genome_bp": 5_000_000,
            "collapse_genbank_refseq_pairs": True,
        },
        "alias_rule": {
            "run_fields": ["strain", "isolate"],
            "assembly_fields": ["strain", "isolate", "biosample strain/isolate"],
            "normalization": "NFKC, casefold, remove non-alphanumeric",
            "require_nonempty": True, "require_unique_canonical_assembly": True,
            "prohibited": ["sample_alias", "sample_title", "substring", "free_text"],
            "provenance": "provisional_until_full_read_identity_audit",
        },
        "identity_audit": {
            "minimum_sample_pairs": 49_000,
            "minimum_target_21mer_containment": 0.80,
            "minimum_next_best_margin": 0.02,
            "minimum_supported_assembly_bins": 95,
        },
    }


def _canonical_report(report: dict, v7_accessions: set[str]) -> tuple[str, dict]:
    accession = report.get("current_accession") or report.get("accession") or ""
    paired = report.get("paired_accession")
    if paired in v7_accessions:
        accession = paired
    return accession, report


def _assembly_aliases(report: dict) -> set[str]:
    info = report.get("assembly_info", {})
    organism = report.get("organism", {})
    names = organism.get("infraspecific_names", {})
    sample = info.get("biosample", {})
    values = {names.get("strain"), names.get("isolate"),
              sample.get("strain"), sample.get("isolate")}
    for attribute in sample.get("attributes", []):
        if str(attribute.get("name") or "").casefold() in {"strain", "isolate"}:
            values.add(attribute.get("value"))
    return {normalize(value) for value in values if normalize(value)}


def resolve_aliases(contract: dict) -> dict:
    v7 = read_json(V7)
    v7_rows = {row["accession"]: row for row in v7["assemblies"]}
    v7_accessions = set(v7_rows)
    raw = read_gzip_json(V13A2_RAW)
    aliases: dict[str, set[str]] = {}
    assembly_rows: dict[str, dict] = {}
    for report in raw["ncbi"]["reports"]:
        stats = report.get("assembly_stats", {})
        size = int(stats.get("total_sequence_length") or 0)
        if not 3_000_000 <= size <= 5_000_000:
            continue
        accession, canonical = _canonical_report(report, v7_accessions)
        assembly_rows.setdefault(accession, canonical)
        for value in _assembly_aliases(report):
            aliases.setdefault(value, set()).add(accession)
    unique_aliases = {value: next(iter(accessions)) for value, accessions in aliases.items()
                      if len(accessions) == 1}
    run_map = {row["run_accession"]: row for row in read_gzip_json(V13_RAW)["rows"]}
    d04, d06 = _ranking(v7, "HDE04"), _ranking(v7, "HDE06")
    rules = read_json(V13A2_RESULT)
    classification_rules = read_json(
        RESULTS / "kmer_sphere_v13a2_recovery_contract.json"
    )["classification"]
    matches = []
    for run_accession in contract["run_universe"]["run_accessions"]:
        run = run_map[run_accession]
        values = sorted({normalize(run.get(field)) for field in ("strain", "isolate")
                         if normalize(run.get(field))})
        accessions = sorted({unique_aliases[value] for value in values
                             if value in unique_aliases})
        if len(accessions) != 1:
            continue
        accession = accessions[0]
        report = assembly_rows[accession]
        row = {
            "run": run, "assembly_accession": accession,
            "assembly_biosample": report.get("assembly_info", {}).get("biosample", {})
                                      .get("accession"),
            "matched_normalized_values": [value for value in values
                                           if unique_aliases.get(value) == accession],
            "provenance": "provisional_unique_exact_strain_or_isolate",
            "identity_audit_required": True,
        }
        if accession in v7_accessions:
            row.update({
                "classification_status": "known_v7",
                "hde04_sketch_distance": d04[accession],
                "hde06_sketch_distance": d06[accession],
                "classification": classify_distances(
                    d04[accession], d06[accession], classification_rules
                ),
            })
        else:
            row.update({"classification_status": "novel_pending_fasta",
                        "classification": "pending"})
        matches.append(row)
    hde06 = [row for row in matches if row["classification"] == "HDE06"]
    studies = sorted({row["run"].get("study_accession") for row in hde06})
    return {
        "schema_version": 1, "experiment": contract["experiment"], "status": "complete",
        "contract_sha256": sha256_path(CONTRACT),
        "assembly_alias_values": len(aliases),
        "unique_assembly_alias_values": len(unique_aliases),
        "resolved_run_aliases": matches,
        "novel_pending_assemblies": sorted({row["assembly_accession"] for row in matches
                                            if row["classification"] == "pending"}),
        "new_hde06_provisional_aliases": hde06,
        "hde06_provisional_alias_count": len(hde06),
        "hde06_studies": studies,
        "identity_audit_authorized": bool(hde06),
        "potential_to_fill_v13b_hde06_gate": len(hde06) >= 3 and len(studies) >= 2,
        "advance_to_v13b": False,
        "advance_to_terminal_strain_claim": False,
        "advance_to_open_world_claim": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-contract", action="store_true")
    parser.add_argument("--resolve", action="store_true")
    args = parser.parse_args()
    if args.freeze_contract:
        if not CONTRACT.exists():
            write_json(CONTRACT, build_contract())
        payload = read_json(CONTRACT)
        print(json.dumps({"contract": str(CONTRACT.relative_to(ROOT)),
                          "unresolved_runs": payload["run_universe"]
                                                    ["unresolved_new_run_count"]}))
    elif args.resolve:
        write_json(RESULT, resolve_aliases(read_json(CONTRACT)))
        payload = read_json(RESULT)
        print(json.dumps({"resolved_aliases": len(payload["resolved_run_aliases"]),
                          "hde06_aliases": payload["hde06_provisional_alias_count"],
                          "studies": payload["hde06_studies"],
                          "identity_audit_authorized": payload["identity_audit_authorized"]}))
    else:
        parser.error("choose --freeze-contract or --resolve")


if __name__ == "__main__":
    main()
