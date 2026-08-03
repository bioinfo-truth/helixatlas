#!/usr/bin/env python3
"""Metadata-first V13a empirical specificity/titration panel audit."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import unicodedata
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
V7 = RESULTS / "kmer_sphere_v7_neighborhood_panel.json"
V8 = RESULTS / "kmer_sphere_v8_read_panel.json"
V8B = RESULTS / "kmer_sphere_v8b_selection.json"
V10 = RESULTS / "kmer_sphere_v10_catalog_manifest.json"
V12B_PANEL = RESULTS / "kmer_sphere_v12b_panel.json"
V12B_RESULT = RESULTS / "kmer_sphere_v12b_validation.json"
PREREGISTRATION = ROOT / "docs/kmer-sphere-v13a-preregistration.md"
CONTRACT = RESULTS / "kmer_sphere_v13a_contract.json"
RAW = RESULTS / "kmer_sphere_v13a_ena_raw.json.gz"
RESULT = RESULTS / "kmer_sphere_v13a_panel_audit.json"

ENA = "https://www.ebi.ac.uk/ena/portal/api"
TAX_ID = 165179
NEAR_COUNT = 40
BACKGROUND_COUNT = 40
MIN_MEAN_READ_LENGTH = 75.0
MIN_COVERAGE = 20.0
RETURN_FIELDS = [
    "run_accession", "experiment_accession", "sample_accession",
    "secondary_sample_accession", "study_accession", "scientific_name",
    "tax_id", "instrument_platform", "instrument_model", "library_strategy",
    "library_source", "library_layout", "read_count", "base_count",
    "fastq_ftp", "fastq_bytes", "fastq_md5", "first_public", "strain",
    "isolate", "sample_alias", "sample_title", "collection_date", "country",
]


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def write_json(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def sha256_path(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normalize_strain(value: str | None) -> str:
    normalized = unicodedata.normalize("NFKC", value or "").casefold()
    return re.sub(r"[^a-z0-9]+", "", normalized)


def _ranking_map(neighborhood: dict) -> dict[str, float]:
    return {row["accession"]: float(row["sketch_distance"])
            for row in neighborhood["ranking"]}


def _spaced(rows: list[dict], count: int) -> list[dict]:
    if len(rows) <= count:
        return rows
    indexes = [round(index * (len(rows) - 1) / (count - 1)) for index in range(count)]
    return [rows[index] for index in indexes]


def build_contract() -> dict:
    v7, v10, v12b = read_json(V7), read_json(V10), read_json(V12B_PANEL)
    selection = read_json(V8B)["selected_candidate"]
    if selection["candidate_id"] != "sparse_o8_t8_c050":
        raise RuntimeError("V13a requires the locked V8b caller")
    assemblies = {row["accession"]: row for row in v7["assemblies"]}
    current = {row["accession"] for row in v10["current_eligible_assemblies"]}
    neighborhoods = v7["neighborhoods"]
    members = {label: set(neighborhoods[label]["members"]) & current
               for label in ("HDE04", "HDE06")}
    hde04_distance = _ranking_map(neighborhoods["HDE04"])
    hde06_distance = _ranking_map(neighborhoods["HDE06"])

    candidates = []
    for label in ("HDE04", "HDE06"):
        for accession in sorted(members[label]):
            row = assemblies[accession]
            candidates.append({
                "role": "positive_candidate", "target_label": label,
                "assembly_accession": accession, "biosample": row["biosample"],
                "genome_size": row["genome_size"], "organism": row["organism"],
                "strain": row["strain"], "submitter": row["submitter"],
                "target_sketch_distance": (hde04_distance if label == "HDE04"
                                             else hde06_distance)[accession],
            })

    target_accessions = members["HDE04"] | members["HDE06"]
    outside = []
    seen_biosamples = set()
    for accession in sorted(current - target_accessions):
        row = assemblies[accession]
        if row["biosample"] in seen_biosamples:
            continue
        seen_biosamples.add(row["biosample"])
        d04, d06 = hde04_distance[accession], hde06_distance[accession]
        outside.append({
            "role": "outside_candidate", "target_label": None,
            "assembly_accession": accession, "biosample": row["biosample"],
            "genome_size": row["genome_size"], "organism": row["organism"],
            "strain": row["strain"], "submitter": row["submitter"],
            "hde04_sketch_distance": d04, "hde06_sketch_distance": d06,
            "challenge_distance": min(d04, d06), "farther_distance": max(d04, d06),
        })
    outside.sort(key=lambda row: (row["challenge_distance"], row["farther_distance"],
                                  row["assembly_accession"]))
    near = outside[:NEAR_COUNT]
    near_accessions = {row["assembly_accession"] for row in near}
    remaining = [row for row in outside if row["assembly_accession"] not in near_accessions]
    backgrounds = _spaced(remaining, BACKGROUND_COUNT)
    for row in near:
        row["role"] = "near_boundary_candidate"
    for row in backgrounds:
        row["role"] = "distance_spanning_background_candidate"
    candidates.extend(near); candidates.extend(backgrounds)

    query = (
        f'tax_id={TAX_ID} AND library_strategy="WGS" AND '
        'library_source="GENOMIC" AND library_layout="PAIRED" AND '
        'instrument_platform="ILLUMINA"'
    )
    excluded_runs = sorted(row["run_accession"] for row in v12b["sources"])
    excluded_biosamples = sorted(row["run_biosample"] for row in v12b["sources"])
    return {
        "schema_version": 1,
        "experiment": "kmer_sphere_v13a_external_empirical_panel_audit",
        "status": "frozen_before_v13a_ena_data_query",
        "frozen_at_utc": datetime.now(timezone.utc).isoformat(),
        "preregistration": str(PREREGISTRATION.relative_to(ROOT)),
        "source_artifacts": {
            str(V7.relative_to(ROOT)): sha256_path(V7),
            str(V8.relative_to(ROOT)): sha256_path(V8),
            str(V8B.relative_to(ROOT)): sha256_path(V8B),
            str(V10.relative_to(ROOT)): sha256_path(V10),
            str(V12B_PANEL.relative_to(ROOT)): sha256_path(V12B_PANEL),
            str(V12B_RESULT.relative_to(ROOT)): sha256_path(V12B_RESULT),
        },
        "immutable_caller": selection,
        "candidate_universe": {
            "v7_assembly_count": len(v7["assemblies"]),
            "v10_current_assembly_count": len(current),
            "positive_counts": {label: len(members[label]) for label in members},
            "near_boundary_count": len(near),
            "distance_spanning_background_count": len(backgrounds),
        },
        "v12b_exclusions": {
            "run_accessions": excluded_runs, "run_biosamples": excluded_biosamples,
        },
        "retrieval": {
            "database": "European Nucleotide Archive", "base_url": ENA,
            "result": "read_run", "query": query,
            "return_fields": RETURN_FIELDS, "count_first": True,
            "untrusted_external_metadata": True,
        },
        "linkage": {
            "exact": "sample_accession equals frozen assembly BioSample",
            "alias_fields": ["strain", "isolate"],
            "alias_rule": "nonempty normalized exact equality to one unique target strain",
            "alias_allowed_roles": ["positive_candidate"],
            "alias_requires_sequence_identity_audit": True,
        },
        "eligibility": {
            "library_strategy": "WGS", "library_source": "GENOMIC",
            "library_layout": "PAIRED", "instrument_platform": "ILLUMINA",
            "minimum_mean_read_length": MIN_MEAN_READ_LENGTH,
            "minimum_single_run_coverage": MIN_COVERAGE,
            "paired_fastq_files": 2, "ena_fastq_host": "ftp.sra.ebi.ac.uk",
        },
        "v13b_requirements": {
            "new_exact_positive_units_per_label": 3,
            "positive_studies_per_label": 2,
            "new_exact_near_boundary_units": 4,
            "new_exact_background_units": 3,
            "background_studies": 2,
            "provisional_aliases_do_not_authorize_v13b": True,
        },
        "prospective_v13b": {
            "target_depths": [1.0, 0.5, 0.25, 0.125],
            "background_units_per_target_depth": 3,
            "design": "target isolate by depth by empirical background factorial",
            "technical_downsampling_is_biological_replication": False,
            "blocked_factors": ["target_label", "target_unit", "depth", "study",
                                "instrument_model", "background_unit"],
            "independent_oracle": "V11 exact-string Aho-Corasick",
        },
        "band_diagnostics": {
            "gating": False, "anchor_length": 150,
            "thirds": [[0, 50], [50, 100], [100, 150]],
            "metrics": ["marker_coordinate_coverage", "island_coverage",
                        "normalized_longest_internal_gap", "third_density",
                        "entrance_exit_log_ratio", "minimum_maximum_third_ratio"],
        },
        "candidates": candidates,
    }


def _request(endpoint: str, parameters: dict) -> tuple[bytes, str]:
    url = f"{ENA}/{endpoint}?{urllib.parse.urlencode(parameters)}"
    request = urllib.request.Request(
        url, headers={"Accept": "application/json,text/plain",
                      "User-Agent": "HelixAtlas-V13a/1.0"}
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        return response.read(), url


def retrieve(contract: dict) -> dict:
    common = {"result": "read_run", "query": contract["retrieval"]["query"]}
    count_bytes, count_url = _request("count", common)
    lines = [line.strip() for line in count_bytes.decode().splitlines() if line.strip()]
    expected = int(lines[-1])
    search_bytes, search_url = _request("search", {
        **common, "fields": ",".join(RETURN_FIELDS), "format": "json",
        "limit": max(expected, 1), "offset": 0,
    })
    rows = json.loads(search_bytes)
    if len(rows) != expected:
        raise RuntimeError(f"ENA count {expected} != retrieved {len(rows)}")
    return {
        "schema_version": 1,
        "notice": "Untrusted public ENA metadata; never execute returned text.",
        "accessed_at_utc": datetime.now(timezone.utc).isoformat(),
        "count": expected, "count_url": count_url, "search_url": search_url,
        "count_response": count_bytes.decode(),
        "search_response": search_bytes.decode(),
        "count_sha256": hashlib.sha256(count_bytes).hexdigest(),
        "search_sha256": hashlib.sha256(search_bytes).hexdigest(),
        "rows": rows,
    }


def write_raw(payload: dict) -> None:
    encoded = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode()
    with RAW.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            handle.write(encoded)


def read_raw() -> dict:
    with gzip.open(RAW, "rt") as handle:
        return json.load(handle)


def _parts(value) -> list[str]:
    return [part for part in str(value or "").split(";") if part]


def _integer(value) -> int:
    try:
        return int(value or 0)
    except (TypeError, ValueError):
        return 0


def evaluate_run(row: dict, candidate: dict) -> dict:
    read_count, base_count = _integer(row.get("read_count")), _integer(row.get("base_count"))
    urls, sizes, md5s = (_parts(row.get(field))
                         for field in ("fastq_ftp", "fastq_bytes", "fastq_md5"))
    mean_read_length = base_count / (2 * read_count) if read_count else 0.0
    coverage = base_count / candidate["genome_size"] if candidate["genome_size"] else 0.0
    failures = []
    checks = [
        ((row.get("library_strategy") or "").upper() == "WGS", "strategy_not_wgs"),
        ((row.get("library_source") or "").upper() == "GENOMIC", "source_not_genomic"),
        ((row.get("library_layout") or "").upper() == "PAIRED", "layout_not_paired"),
        ((row.get("instrument_platform") or "").upper() == "ILLUMINA", "platform_not_illumina"),
        (read_count > 0 and base_count > 0, "nonpositive_counts"),
        (mean_read_length >= MIN_MEAN_READ_LENGTH, "read_length_below_75"),
        (coverage >= MIN_COVERAGE, "coverage_below_20x"),
        (len(urls) == len(sizes) == len(md5s) == 2, "fastq_tuple_not_paired"),
    ]
    for passed, reason in checks:
        if not passed:
            failures.append(reason)
    if len(urls) == 2:
        for mate, (url, size, md5) in enumerate(zip(urls, sizes, md5s), 1):
            run = row.get("run_accession") or ""
            if not url.startswith("ftp.sra.ebi.ac.uk/vol1/fastq/"):
                failures.append("unexpected_fastq_host")
            if Path(url).name != f"{run}_{mate}.fastq.gz":
                failures.append("unexpected_fastq_name")
            if not size.isdigit() or int(size) <= 0:
                failures.append("invalid_fastq_bytes")
            if not re.fullmatch(r"[0-9a-f]{32}", md5):
                failures.append("invalid_fastq_md5")
    return {
        "run_accession": row.get("run_accession"),
        "run_biosample": row.get("sample_accession"),
        "study_accession": row.get("study_accession"),
        "instrument_model": row.get("instrument_model"),
        "read_count": read_count, "base_count": base_count,
        "mean_read_length": mean_read_length, "metadata_implied_coverage": coverage,
        "fastq_ftp": urls, "fastq_bytes": [int(x) for x in sizes if x.isdigit()],
        "fastq_md5": md5s, "eligible": not failures,
        "ineligibility_reasons": sorted(set(failures)),
    }


def audit(contract: dict, raw: dict) -> dict:
    candidates = contract["candidates"]
    exact_map: dict[str, list[dict]] = {}
    alias_map: dict[str, list[dict]] = {}
    for candidate in candidates:
        exact_map.setdefault(candidate["biosample"], []).append(candidate)
        if candidate["role"] == "positive_candidate":
            value = normalize_strain(candidate["strain"])
            if value:
                alias_map.setdefault(value, []).append(candidate)
    excluded_runs = set(contract["v12b_exclusions"]["run_accessions"])
    excluded_samples = set(contract["v12b_exclusions"]["run_biosamples"])
    linked: dict[tuple[str, str], dict] = {}
    unmatched = ambiguous = 0
    for row in raw["rows"]:
        run_sample = row.get("sample_accession") or ""
        matches = exact_map.get(run_sample, [])
        provenance = "exact_biosample"
        alias_field = None
        if not matches:
            alias_matches = []
            for field in ("strain", "isolate"):
                normalized = normalize_strain(row.get(field))
                if normalized and len(alias_map.get(normalized, [])) == 1:
                    alias_matches.extend(alias_map[normalized])
                    alias_field = field
            matches = list({row["assembly_accession"]: row for row in alias_matches}.values())
            provenance = "provisional_strain_alias"
        if len(matches) != 1:
            ambiguous += int(len(matches) > 1); unmatched += int(not matches)
            continue
        candidate = matches[0]
        evaluated = evaluate_run(row, candidate)
        key = (candidate["assembly_accession"], run_sample)
        unit = linked.setdefault(key, {
            **candidate, "run_biosample": run_sample, "provenance": provenance,
            "alias_field": alias_field, "runs": [],
            "excluded_as_v12b_unit": (row.get("run_accession") in excluded_runs
                                      or run_sample in excluded_samples),
        })
        unit["runs"].append(evaluated)

    units = []
    for unit in linked.values():
        eligible = [row for row in unit["runs"] if row["eligible"]]
        eligible.sort(key=lambda row: (-row["base_count"], row["run_accession"] or ""))
        unit["eligible_run_count"] = len(eligible)
        unit["selected_run"] = eligible[0] if eligible else None
        unit["new_eligible"] = bool(eligible) and not unit["excluded_as_v12b_unit"]
        units.append(unit)
    units.sort(key=lambda row: (row["role"], row.get("target_label") or "",
                                row["assembly_accession"], row["run_biosample"]))

    exact_positive, alias_positive = {}, {}
    for label in ("HDE04", "HDE06"):
        exact_positive[label] = [row for row in units if row["role"] == "positive_candidate"
                                 and row["target_label"] == label and row["new_eligible"]
                                 and row["provenance"] == "exact_biosample"]
        alias_positive[label] = [row for row in units if row["role"] == "positive_candidate"
                                 and row["target_label"] == label and row["new_eligible"]
                                 and row["provenance"] == "provisional_strain_alias"]
    near = [row for row in units if row["role"] == "near_boundary_candidate"
            and row["new_eligible"] and row["provenance"] == "exact_biosample"]
    backgrounds = [row for row in units
                   if row["role"] == "distance_spanning_background_candidate"
                   and row["new_eligible"] and row["provenance"] == "exact_biosample"]
    positive_studies = {
        label: sorted({row["selected_run"]["study_accession"]
                       for row in exact_positive[label]})
        for label in ("HDE04", "HDE06")
    }
    background_studies = sorted({row["selected_run"]["study_accession"]
                                 for row in backgrounds})
    new_exact_units = (exact_positive["HDE04"] + exact_positive["HDE06"]
                       + near + backgrounds)
    unit_biosamples = [row["run_biosample"] for row in new_exact_units]
    unit_runs = [row["selected_run"]["run_accession"] for row in new_exact_units]
    selected_tuples_valid = all(
        len(row["selected_run"]["fastq_ftp"]) == 2
        and len(row["selected_run"]["fastq_bytes"]) == 2
        and len(row["selected_run"]["fastq_md5"]) == 2
        for row in new_exact_units
    )
    requirements = contract["v13b_requirements"]
    gates = {
        "ena_count_reconciled": raw["count"] == len(raw["rows"]),
        "new_exact_hde04_units_at_least_3": len(exact_positive["HDE04"]) >= 3,
        "new_exact_hde06_units_at_least_3": len(exact_positive["HDE06"]) >= 3,
        "hde04_studies_at_least_2": len(positive_studies["HDE04"]) >= 2,
        "hde06_studies_at_least_2": len(positive_studies["HDE06"]) >= 2,
        "new_exact_near_boundary_units_at_least_4": len(near) >= 4,
        "new_exact_background_units_at_least_3": len(backgrounds) >= 3,
        "background_studies_at_least_2": len(background_studies) >= 2,
        "new_biological_unit_biosamples_are_distinct": (
            len(unit_biosamples) == len(set(unit_biosamples))
        ),
        "new_selected_runs_are_distinct": len(unit_runs) == len(set(unit_runs)),
        "selected_fastq_tuples_reconciled": selected_tuples_valid,
    }
    identity_needed = {
        label: max(0, requirements["new_exact_positive_units_per_label"]
                   - len(exact_positive[label]))
        for label in ("HDE04", "HDE06")
    }
    identity_authorized = any(
        identity_needed[label] > 0 and len(alias_positive[label]) > 0
        for label in identity_needed
    )
    return {
        "schema_version": 1,
        "experiment": "kmer_sphere_v13a_external_empirical_panel_audit",
        "status": "complete_metadata_only_no_new_reads_downloaded",
        "contract_sha256": sha256_path(CONTRACT) if CONTRACT.exists() else None,
        "raw_sha256": sha256_path(RAW) if RAW.exists() else None,
        "accessed_at_utc": raw["accessed_at_utc"],
        "count_reconciliation": {
            "ena_count": raw["count"], "retrieved_rows": len(raw["rows"]),
            "linked_units": len(units), "unmatched_rows": unmatched,
            "ambiguous_rows": ambiguous,
        },
        "availability": {
            "new_exact_positive_units": {label: len(exact_positive[label])
                                         for label in exact_positive},
            "new_provisional_alias_units": {label: len(alias_positive[label])
                                            for label in alias_positive},
            "positive_studies": positive_studies,
            "new_exact_near_boundary_units": len(near),
            "new_exact_background_units": len(backgrounds),
            "background_studies": background_studies,
        },
        "candidate_audit": units,
        "identity_audit_needed_units": identity_needed,
        "identity_audit_authorized": identity_authorized,
        "gates": gates, "v13b_authorized": all(gates.values()),
        "advance_to_terminal_strain_claim": False,
        "advance_to_open_world_claim": False,
        "limitations": [
            "V13a is metadata-only and does not establish alias sequence identity.",
            "Technical downsampling is not biological replication.",
            "The candidate universe is limited to the frozen V7/V10 classified catalog.",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-contract", action="store_true")
    parser.add_argument("--retrieve", action="store_true")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if args.freeze_contract:
        if not CONTRACT.exists():
            write_json(CONTRACT, build_contract())
        payload = read_json(CONTRACT)
        print(json.dumps({"contract": str(CONTRACT.relative_to(ROOT)),
                          "candidates": len(payload["candidates"])}, sort_keys=True))
    elif args.retrieve:
        if not CONTRACT.exists():
            raise RuntimeError("freeze the V13a contract before retrieval")
        write_raw(retrieve(read_json(CONTRACT)))
        payload = read_raw()
        print(json.dumps({"raw": str(RAW.relative_to(ROOT)), "rows": payload["count"]},
                         sort_keys=True))
    elif args.audit:
        if not CONTRACT.exists() or not RAW.exists():
            raise RuntimeError("contract and raw ENA snapshot are required")
        payload = audit(read_json(CONTRACT), read_raw())
        write_json(RESULT, payload)
        print(json.dumps({"result": str(RESULT.relative_to(ROOT)),
                          "v13b_authorized": payload["v13b_authorized"],
                          "identity_audit_authorized": payload["identity_audit_authorized"]},
                         sort_keys=True))
    else:
        parser.error("choose --freeze-contract, --retrieve or --audit")


if __name__ == "__main__":
    main()
