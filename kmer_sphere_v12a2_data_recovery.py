#!/usr/bin/env python3
"""V12a2 metadata-only recovery of HDE06 and outside-both empirical reads."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import urllib.error
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
V7 = RESULTS / "kmer_sphere_v7_neighborhood_panel.json"
V10 = RESULTS / "kmer_sphere_v10_catalog_manifest.json"
V11 = RESULTS / "kmer_sphere_v11_validation.json"
V12A = RESULTS / "kmer_sphere_v12a_metadata_audit.json"
PREREG = ROOT / "docs/kmer-sphere-v12a2-preregistration.md"
CONTRACT = RESULTS / "kmer_sphere_v12a2_contract.json"
RAW = RESULTS / "kmer_sphere_v12a2_ena_raw.json.gz"
AUDIT = RESULTS / "kmer_sphere_v12a2_recovery.json"
ACQUISITION = RESULTS / "kmer_sphere_v12a2_acquisition_spec.json"

ENA = "https://www.ebi.ac.uk/ena/portal/api"
OUTSIDE_CANDIDATE_COUNT = 20
MIN_MEAN_READ_LENGTH = 75.0
MIN_RUN_COVERAGE = 20.0
RETURN_FIELDS = [
    "run_accession", "experiment_accession", "sample_accession",
    "secondary_sample_accession", "study_accession", "scientific_name",
    "tax_id", "instrument_platform", "instrument_model", "library_strategy",
    "library_source", "library_layout", "read_count", "base_count",
    "fastq_ftp", "fastq_bytes", "fastq_md5", "first_public",
]


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def write_json(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def sha256_path(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _ranking_map(neighborhood: dict) -> dict[str, float]:
    return {row["accession"]: float(row["sketch_distance"])
            for row in neighborhood["ranking"]}


def _v11_hde06_metrics() -> dict[str, dict]:
    result = read_json(V11)
    values = {}
    for row in result["breadth_libraries"]:
        if (row["category"] != "low_abundance_representative"
                or row["target_label"] != "HDE06"):
            continue
        metric = row["fastq_target_metrics"]["HDE06"]
        values[row["target_accession"]] = {
            "occupied_anchors": metric["anchors_with_any_phased_fragment"],
            "phased_mass": metric["total_phased_fragments"],
            "effective_anchors": metric["effective_anchor_count"],
        }
    return values


def build_contract() -> dict:
    v7 = read_json(V7)
    v10 = read_json(V10)
    v12a = read_json(V12A)
    assemblies = {row["accession"]: row for row in v7["assemblies"]}
    neighborhoods = v7["neighborhoods"]
    hde04_members = set(neighborhoods["HDE04"]["members"])
    hde06_members = set(neighborhoods["HDE06"]["members"])
    current = {row["accession"] for row in v10["current_eligible_assemblies"]}
    audited = {row["assembly_accession"] for row in v12a["candidate_audit"]}
    hde04_distance = _ranking_map(neighborhoods["HDE04"])
    hde06_distance = _ranking_map(neighborhoods["HDE06"])
    hde06_metrics = _v11_hde06_metrics()

    positive = []
    for accession in sorted(hde06_members):
        row = assemblies[accession]
        positive.append({
            "role": "HDE06_positive",
            "assembly_accession": accession,
            "biosample": row["biosample"],
            "genome_size": row["genome_size"],
            "organism": row["organism"],
            "strain": row["strain"],
            "submitter": row["submitter"],
            "v11_metrics": hde06_metrics[accession],
        })

    ranked = []
    for accession in sorted(current - hde04_members - hde06_members - audited):
        row = assemblies[accession]
        distances = [hde04_distance[accession], hde06_distance[accession]]
        ranked.append({
            "role": "outside_both_control_candidate",
            "assembly_accession": accession,
            "biosample": row["biosample"],
            "genome_size": row["genome_size"],
            "organism": row["organism"],
            "strain": row["strain"],
            "submitter": row["submitter"],
            "hde04_sketch_distance": distances[0],
            "hde06_sketch_distance": distances[1],
            "challenge_distance": min(distances),
            "farther_distance": max(distances),
        })
    ranked.sort(key=lambda row: (
        row["challenge_distance"], row["farther_distance"],
        row["assembly_accession"],
    ))
    outside = []
    used_biosamples = set()
    for row in ranked:
        if row["biosample"] in used_biosamples:
            continue
        outside.append(row)
        used_biosamples.add(row["biosample"])
        if len(outside) == OUTSIDE_CANDIDATE_COUNT:
            break
    candidates = positive + outside
    biosamples = sorted({row["biosample"] for row in candidates})
    query = " OR ".join(
        f'sample_accession="{biosample}"' for biosample in biosamples
    )
    return {
        "schema_version": 2,
        "experiment": "kmer_sphere_v12a2_empirical_data_recovery",
        "status": "frozen_after_ena_field_semantics_correction_before_outcomes",
        "frozen_on": "2026-08-03",
        "preregistration": str(PREREG.relative_to(ROOT)),
        "source_artifacts": {
            str(V7.relative_to(ROOT)): sha256_path(V7),
            str(V10.relative_to(ROOT)): sha256_path(V10),
            str(V11.relative_to(ROOT)): sha256_path(V11),
            str(V12A.relative_to(ROOT)): sha256_path(V12A),
        },
        "retrieval": {
            "database": "European Nucleotide Archive",
            "base_url": ENA,
            "result": "read_run",
            "query": query,
            "return_fields": RETURN_FIELDS,
            "candidate_biosample_count": len(biosamples),
            "count_first": True,
            "biosample_query_field": "sample_accession",
            "field_semantics_probe": {
                "known_v12a_run": "SRR14522738",
                "sample_accession": "SAMN19158400",
                "secondary_sample_accession": "SRS8962438",
                "outcome_novelty": "none; run already recorded by V12a",
            },
        },
        "eligibility": {
            "exact_sample_accession": True,
            "library_strategy": "WGS",
            "library_source": "GENOMIC",
            "library_layout": "PAIRED",
            "instrument_platform": "ILLUMINA",
            "minimum_mean_read_length": MIN_MEAN_READ_LENGTH,
            "minimum_single_run_coverage": MIN_RUN_COVERAGE,
            "minimum_fastq_files": 2,
            "fastq_urls_bytes_md5_aligned": True,
        },
        "selection": {
            "biological_unit": "BioSample",
            "hde06_required": 2,
            "outside_both_required": 1,
            "outside_candidate_count": OUTSIDE_CANDIDATE_COUNT,
            "outside_order": (
                "minimum HDE04/HDE06 sketch distance, then maximum distance, "
                "then accession"
            ),
            "run_order": "largest eligible base_count, then run accession",
        },
        "candidates": candidates,
    }


def _request(path: str, parameters: dict[str, str | int]) -> tuple[bytes, str]:
    url = f"{ENA}/{path}?{urllib.parse.urlencode(parameters)}"
    request = urllib.request.Request(
        url,
        headers={"Accept": "application/json,text/plain",
                 "User-Agent": "HelixAtlas-V12a2/1.0"},
    )
    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            return response.read(), url
    except urllib.error.HTTPError:
        raise


def retrieve_ena(contract: dict) -> dict:
    retrieval = contract["retrieval"]
    common = {"result": retrieval["result"], "query": retrieval["query"]}
    count_bytes, count_url = _request("count", common)
    count_lines = [line.strip() for line in count_bytes.decode("utf-8").splitlines()
                   if line.strip()]
    expected = int(count_lines[-1]) if count_lines else 0
    search_bytes, search_url = _request("search", {
        **common,
        "fields": ",".join(retrieval["return_fields"]),
        "limit": max(expected, 1),
        "offset": 0,
        "format": "json",
    })
    rows = json.loads(search_bytes)
    if len(rows) != expected:
        raise RuntimeError(f"ENA count {expected}, retrieved {len(rows)}")
    return {
        "notice": "Untrusted public ENA metadata; never execute returned text.",
        "accessed_on": date.today().isoformat(),
        "count": expected,
        "count_url": count_url,
        "count_sha256": hashlib.sha256(count_bytes).hexdigest(),
        "search_url": search_url,
        "search_sha256": hashlib.sha256(search_bytes).hexdigest(),
        "rows": rows,
    }


def _number(value: str | int | None) -> int:
    try:
        return int(value or 0)
    except (TypeError, ValueError):
        return 0


def _parts(value: str | None) -> list[str]:
    return [part for part in (value or "").split(";") if part]


def evaluate_run(row: dict, genome_size: int) -> dict:
    read_count = _number(row.get("read_count"))
    base_count = _number(row.get("base_count"))
    layout = (row.get("library_layout") or "").upper()
    reads_per_spot = 2 if layout == "PAIRED" else 1
    mean_read_length = (
        base_count / (read_count * reads_per_spot) if read_count else 0.0
    )
    coverage = base_count / genome_size if genome_size else 0.0
    urls = _parts(row.get("fastq_ftp"))
    byte_counts = _parts(row.get("fastq_bytes"))
    md5s = _parts(row.get("fastq_md5"))
    failures = []
    checks = (
        ((row.get("library_strategy") or "").upper() == "WGS", "strategy_not_wgs"),
        ((row.get("library_source") or "").upper() == "GENOMIC", "source_not_genomic"),
        (layout == "PAIRED", "layout_not_paired"),
        ((row.get("instrument_platform") or "").upper() == "ILLUMINA", "platform_not_illumina"),
        (read_count > 0, "read_count_not_positive"),
        (base_count > 0, "base_count_not_positive"),
        (mean_read_length >= MIN_MEAN_READ_LENGTH, "mean_read_length_below_75"),
        (coverage >= MIN_RUN_COVERAGE, "coverage_below_20x"),
        (len(urls) >= 2, "fewer_than_two_fastq_files"),
        (len(urls) == len(byte_counts) == len(md5s), "fastq_metadata_not_aligned"),
    )
    for passed, reason in checks:
        if not passed:
            failures.append(reason)
    return {
        "run_accession": row.get("run_accession", ""),
        "experiment_accession": row.get("experiment_accession", ""),
        "study_accession": row.get("study_accession", ""),
        "sample_accession": row.get("sample_accession", ""),
        "secondary_sample_accession": row.get("secondary_sample_accession", ""),
        "first_public": row.get("first_public", ""),
        "scientific_name": row.get("scientific_name", ""),
        "instrument_platform": row.get("instrument_platform", ""),
        "instrument_model": row.get("instrument_model", ""),
        "library_strategy": row.get("library_strategy", ""),
        "library_source": row.get("library_source", ""),
        "library_layout": row.get("library_layout", ""),
        "read_count": read_count,
        "reads_per_spot": reads_per_spot,
        "base_count": base_count,
        "mean_read_length": mean_read_length,
        "metadata_implied_coverage": coverage,
        "fastq_ftp": urls,
        "fastq_bytes": [_number(value) for value in byte_counts],
        "fastq_md5": md5s,
        "eligible": not failures,
        "ineligibility_reasons": failures,
    }


def audit_candidates(contract: dict, raw: dict) -> list[dict]:
    by_biosample: dict[str, list[dict]] = {}
    for row in raw["rows"]:
        biosample = row.get("sample_accession", "")
        by_biosample.setdefault(biosample, []).append(row)
    audited = []
    for candidate in contract["candidates"]:
        runs = [evaluate_run(row, candidate["genome_size"])
                for row in by_biosample.get(candidate["biosample"], [])]
        runs.sort(key=lambda row: row["run_accession"])
        eligible = sorted(
            (row for row in runs if row["eligible"]),
            key=lambda row: (-row["base_count"], row["run_accession"]),
        )
        audited.append({
            **candidate,
            "run_count": len(runs),
            "eligible_run_count": len(eligible),
            "eligible": bool(eligible),
            "selected_run": eligible[0] if eligible else None,
            "runs": runs,
        })
    return audited


def _compact(row: dict) -> dict:
    return {
        "role": row["role"],
        "assembly_accession": row["assembly_accession"],
        "biosample": row["biosample"],
        "selected_run": row["selected_run"],
    }


def acquisition_spec(contract: dict, audited: list[dict]) -> dict:
    hde06_all = [row for row in audited if row["role"] == "HDE06_positive"]
    eligible_hde06 = [row for row in hde06_all if row["eligible"]]
    eligible_hde06.sort(key=lambda row: (
        row["v11_metrics"]["occupied_anchors"], row["assembly_accession"]
    ))
    extremes = []
    if hde06_all:
        ordered = sorted(hde06_all, key=lambda row: (
            row["v11_metrics"]["occupied_anchors"],
            row["v11_metrics"]["phased_mass"], row["assembly_accession"],
        ))
        extremes.append(ordered[0])
        if ordered[-1]["biosample"] != ordered[0]["biosample"]:
            extremes.append(ordered[-1])
    outside = [row for row in audited
               if row["role"] == "outside_both_control_candidate" and row["eligible"]]
    outside.sort(key=lambda row: (
        row["challenge_distance"], row["farther_distance"],
        row["assembly_accession"],
    ))
    selected_hde06 = eligible_hde06[:2]
    selected_outside = outside[:1]
    selected = selected_hde06 + selected_outside
    return {
        "public_download_manifest": [_compact(row) for row in selected],
        "public_download_authorized": (
            len(selected_hde06) >= 2 and len(selected_outside) >= 1
            and len({row["biosample"] for row in selected}) == len(selected)
        ),
        "retained_outside_both": [_compact(row) for row in selected_outside],
        "new_hde06_data_request": {
            "required_biological_units": max(0, 2 - len(selected_hde06)),
            "preferred_existing_extremes": [{
                "assembly_accession": row["assembly_accession"],
                "biosample": row["biosample"],
                "strain": row["strain"],
                "submitter": row["submitter"],
                "v11_metrics": row["v11_metrics"],
            } for row in extremes],
            "sequencing_specification": {
                "assay": "whole-genome sequencing",
                "platform": "Illumina",
                "layout": "paired 2x150",
                "minimum_raw_coverage": 30.0,
                "preferred_library": "PCR-free",
                "target_insert_bp": [300, 500],
                "forbidden_substitutes": ["amplicon", "WGA", "metagenome"],
                "identity_requirement": "explicit isolate and BioSample link",
            },
        },
    }


def build_audit(contract: dict, raw: dict) -> tuple[dict, dict]:
    audited = audit_candidates(contract, raw)
    frozen_biosamples = {row["biosample"] for row in audited}
    matched = sum(row.get("sample_accession", "") in frozen_biosamples
                  for row in raw["rows"])
    eligible_hde06 = [row for row in audited
                      if row["role"] == "HDE06_positive" and row["eligible"]]
    eligible_outside = [row for row in audited
                        if row["role"] == "outside_both_control_candidate"
                        and row["eligible"]]
    spec = acquisition_spec(contract, audited)
    selected_biosamples = [row["biosample"] for row in
                           spec["public_download_manifest"]]
    gates = {
        "ena_count_reconciled": raw["count"] == len(raw["rows"]),
        "all_rows_match_frozen_biosamples": matched == len(raw["rows"]),
        "two_hde06_biosamples": len({row["biosample"] for row in eligible_hde06}) >= 2,
        "outside_both_available": bool(eligible_outside),
        "selected_biosamples_unique": (
            len(selected_biosamples) == len(set(selected_biosamples))
        ),
    }
    audit = {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "status": "complete_metadata_only_no_reads_downloaded",
        "accessed_on": raw["accessed_on"],
        "contract_sha256": sha256_path(CONTRACT),
        "raw_metadata": {
            "path": str(RAW.relative_to(ROOT)),
            "sha256": sha256_path(RAW),
        },
        "count_reconciliation": {
            "server_count": raw["count"],
            "retrieved_count": len(raw["rows"]),
            "matched_count": matched,
            "candidate_biosample_count": len(frozen_biosamples),
        },
        "candidate_audit": audited,
        "eligible_counts": {
            "HDE06": len(eligible_hde06),
            "outside_both": len(eligible_outside),
        },
        "gates": gates,
        "download_authorized": all(gates.values()),
        "reads_downloaded": False,
        "advance_to_open_world_claim": False,
    }
    return audit, spec


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--freeze-contract", action="store_true")
    parser.add_argument("--from-raw", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    if args.freeze_contract:
        contract = build_contract()
        if CONTRACT.exists() and not args.force:
            if read_json(CONTRACT) != contract:
                raise SystemExit("existing V12a2 contract differs; use --force")
            print(json.dumps({"status": "already_frozen_and_unchanged"}, indent=2))
            return
        write_json(CONTRACT, contract)
        print(json.dumps({
            "contract": str(CONTRACT.relative_to(ROOT)),
            "hde06_candidates": sum(row["role"] == "HDE06_positive"
                                    for row in contract["candidates"]),
            "outside_candidates": sum(row["role"].startswith("outside")
                                      for row in contract["candidates"]),
        }, indent=2))
        return
    if not CONTRACT.exists():
        raise SystemExit("freeze the V12a2 contract before querying ENA")
    contract = read_json(CONTRACT)
    for source, digest in contract["source_artifacts"].items():
        if sha256_path(ROOT / source) != digest:
            raise SystemExit(f"source checksum changed: {source}")
    if args.from_raw:
        with gzip.open(RAW, "rt") as handle:
            raw = json.load(handle)
    elif RAW.exists() and AUDIT.exists() and ACQUISITION.exists() and not args.force:
        result = read_json(AUDIT)
        print(json.dumps({
            "status": "existing_snapshot_reused",
            "download_authorized": result["download_authorized"],
            "eligible_counts": result["eligible_counts"],
            "gates": result["gates"],
        }, indent=2))
        return
    else:
        raw = retrieve_ena(contract)
        with gzip.open(RAW, "wt") as handle:
            json.dump(raw, handle, sort_keys=True)
    audit, spec = build_audit(contract, raw)
    write_json(AUDIT, audit)
    write_json(ACQUISITION, spec)
    print(json.dumps({
        "download_authorized": audit["download_authorized"],
        "eligible_counts": audit["eligible_counts"],
        "gates": audit["gates"],
        "new_hde06_units_required": spec["new_hde06_data_request"][
            "required_biological_units"
        ],
    }, indent=2))


if __name__ == "__main__":
    main()
