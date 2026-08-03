#!/usr/bin/env python3
"""Freeze and run the V12a metadata-only empirical FASTQ availability audit."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from datetime import date
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
V7_PANEL = RESULTS / "kmer_sphere_v7_neighborhood_panel.json"
V11_PANEL = RESULTS / "kmer_sphere_v11_panel.json"
V11_RESULT = RESULTS / "kmer_sphere_v11_validation.json"
PREREG = ROOT / "docs/kmer-sphere-v12a-preregistration.md"
CONTRACT = RESULTS / "kmer_sphere_v12a_contract.json"
RAW = RESULTS / "kmer_sphere_v12a_sra_raw.json.gz"
AUDIT = RESULTS / "kmer_sphere_v12a_metadata_audit.json"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
BACKGROUND_ACCESSION = "GCF_025151535.1"
OUTSIDE_BOTH_ACCESSION = "GCF_009494395.1"
MIN_MEAN_READ_LENGTH = 75.0
MIN_RUN_COVERAGE = 20.0
TOOL_NAME = "helixatlas_v12a"


def sha256_path(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def write_json(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def _local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _text(element: ET.Element | None, default: str = "") -> str:
    if element is None or element.text is None:
        return default
    return element.text.strip()


def _integer(value: str | None) -> int:
    try:
        return int(value or 0)
    except ValueError:
        return 0


def _biosample_accessions(sample: ET.Element | None) -> list[str]:
    if sample is None:
        return []
    values = []
    for node in sample.iter():
        if _local_name(node.tag) != "EXTERNAL_ID":
            continue
        namespace = (node.attrib.get("namespace") or "").lower()
        value = _text(node)
        if namespace == "biosample" and value:
            values.append(value)
    return sorted(set(values))


def parse_sra_xml(xml_text: str) -> list[dict]:
    """Normalize the declared, non-sequence SRA fields from EFetch XML."""
    root = ET.fromstring(xml_text)
    packages = []
    for package in root.iter():
        if _local_name(package.tag) != "EXPERIMENT_PACKAGE":
            continue
        experiment = next((node for node in package
                           if _local_name(node.tag) == "EXPERIMENT"), None)
        sample = next((node for node in package
                       if _local_name(node.tag) == "SAMPLE"), None)
        if experiment is None:
            continue
        descriptor = experiment.find("./DESIGN/LIBRARY_DESCRIPTOR")
        layout_node = (descriptor.find("./LIBRARY_LAYOUT")
                       if descriptor is not None else None)
        layout = ""
        if layout_node is not None and len(layout_node):
            layout = _local_name(layout_node[0].tag).upper()
        platform_node = experiment.find("./PLATFORM")
        platform = ""
        instrument_model = ""
        if platform_node is not None and len(platform_node):
            platform = _local_name(platform_node[0].tag).upper()
            instrument_model = _text(platform_node[0].find("./INSTRUMENT_MODEL"))
        study_ref = experiment.find("./STUDY_REF")
        sample_ref = experiment.find("./DESIGN/SAMPLE_DESCRIPTOR")
        runs = []
        for run in package.findall("./RUN_SET/RUN"):
            statistics = run.find("./Statistics")
            nreads = _integer(statistics.attrib.get("nreads")
                              if statistics is not None else None)
            runs.append({
                "run_accession": run.attrib.get("accession", ""),
                "total_spots": _integer(run.attrib.get("total_spots")),
                "total_bases": _integer(run.attrib.get("total_bases")),
                "nreads": nreads,
            })
        packages.append({
            "experiment_accession": experiment.attrib.get("accession", ""),
            "study_accession": (study_ref.attrib.get("accession", "")
                                if study_ref is not None else ""),
            "sra_sample_accession": (sample_ref.attrib.get("refname", "")
                                     if sample_ref is not None else ""),
            "biosamples": _biosample_accessions(sample),
            "library_strategy": _text(descriptor.find("./LIBRARY_STRATEGY")
                                      if descriptor is not None else None).upper(),
            "library_source": _text(descriptor.find("./LIBRARY_SOURCE")
                                    if descriptor is not None else None).upper(),
            "library_selection": _text(descriptor.find("./LIBRARY_SELECTION")
                                       if descriptor is not None else None),
            "library_layout": layout,
            "platform": platform,
            "instrument_model": instrument_model,
            "runs": runs,
        })
    return packages


def evaluate_run(package: dict, run: dict, genome_size: int) -> dict:
    spots = run["total_spots"]
    bases = run["total_bases"]
    nreads = run["nreads"]
    mean_read_length = bases / (spots * nreads) if spots and nreads else 0.0
    implied_coverage = bases / genome_size if genome_size else 0.0
    failures = []
    checks = (
        (package["library_strategy"] == "WGS", "strategy_not_wgs"),
        (package["library_source"] == "GENOMIC", "source_not_genomic"),
        (package["library_layout"] == "PAIRED", "layout_not_paired"),
        (package["platform"] == "ILLUMINA", "platform_not_illumina"),
        (nreads == 2, "nreads_not_two"),
        (spots > 0, "spots_not_positive"),
        (bases > 0, "bases_not_positive"),
        (mean_read_length >= MIN_MEAN_READ_LENGTH, "mean_read_length_below_75"),
        (implied_coverage >= MIN_RUN_COVERAGE, "coverage_below_20x"),
    )
    for passed, reason in checks:
        if not passed:
            failures.append(reason)
    return {
        **run,
        "experiment_accession": package["experiment_accession"],
        "study_accession": package["study_accession"],
        "library_strategy": package["library_strategy"],
        "library_source": package["library_source"],
        "library_layout": package["library_layout"],
        "platform": package["platform"],
        "instrument_model": package["instrument_model"],
        "mean_read_length": mean_read_length,
        "metadata_implied_coverage": implied_coverage,
        "eligible": not failures,
        "ineligibility_reasons": failures,
    }


def _v11_metrics() -> dict[str, dict]:
    result = read_json(V11_RESULT)
    metrics = {}
    for row in result["breadth_libraries"]:
        if row["category"] != "low_abundance_representative":
            continue
        label = row["target_label"]
        values = row["fastq_target_metrics"][label]
        metrics[row["target_accession"]] = {
            "label": label,
            "occupied_anchors": values["anchors_with_any_phased_fragment"],
            "phased_mass": values["total_phased_fragments"],
            "effective_anchors": values["effective_anchor_count"],
            "maximum_single_anchor_fraction": values[
                "maximum_single_anchor_fraction"
            ],
        }
    return metrics


def build_contract() -> dict:
    v7 = read_json(V7_PANEL)
    v11 = read_json(V11_PANEL)
    assembly_map = {row["accession"]: row for row in v7["assemblies"]}
    metrics = _v11_metrics()
    roles: dict[str, list[dict]] = defaultdict(list)
    for row in v11["libraries"]:
        accession = row["target_accession"]
        role = {
            "category": row["category"],
            "target_label": row["target_label"],
            "expected_labels": row["expected_labels"],
        }
        if role not in roles[accession]:
            roles[accession].append(role)
    roles[BACKGROUND_ACCESSION].append({
        "category": "empirical_background",
        "target_label": None,
        "expected_labels": [],
    })
    missing = sorted(set(roles) - set(assembly_map))
    if missing:
        raise ValueError(f"assemblies absent from v7 panel: {missing}")
    candidates = []
    for accession in sorted(roles):
        assembly = assembly_map[accession]
        candidates.append({
            "assembly_accession": accession,
            "biosample": assembly["biosample"],
            "genome_size": assembly["genome_size"],
            "organism": assembly["organism"],
            "strain": assembly["strain"],
            "submitter": assembly["submitter"],
            "roles": roles[accession],
            "v11_metrics": metrics.get(accession),
        })
    biosamples = sorted({row["biosample"] for row in candidates})
    query = " OR ".join(f'"{value}"[All Fields]' for value in biosamples)
    return {
        "schema_version": 1,
        "experiment": "kmer_sphere_v12a_empirical_fastq_metadata_audit",
        "status": "frozen_before_sra_metadata_query",
        "frozen_on": "2026-08-03",
        "preregistration": str(PREREG.relative_to(ROOT)),
        "source_artifacts": {
            str(V7_PANEL.relative_to(ROOT)): sha256_path(V7_PANEL),
            str(V11_PANEL.relative_to(ROOT)): sha256_path(V11_PANEL),
            str(V11_RESULT.relative_to(ROOT)): sha256_path(V11_RESULT),
        },
        "database": {
            "name": "NCBI Sequence Read Archive",
            "base_url": EUTILS,
            "esearch_database": "sra",
            "query": query,
            "query_biosample_count": len(biosamples),
            "tool": TOOL_NAME,
        },
        "eligibility": {
            "exact_biosample": True,
            "library_strategy": "WGS",
            "library_source": "GENOMIC",
            "library_layout": "PAIRED",
            "platform": "ILLUMINA",
            "nreads": 2,
            "minimum_mean_read_length": MIN_MEAN_READ_LENGTH,
            "minimum_single_run_coverage": MIN_RUN_COVERAGE,
        },
        "selection": {
            "biological_unit": "BioSample",
            "runs_do_not_increase_biological_n": True,
            "run_choice": "maximum eligible total_bases; accession tie-break",
            "positive_choice": (
                "lowest- and highest-V11-margin eligible representative per label, "
                "distinct BioSamples"
            ),
            "required_positive_biosamples_per_label": 2,
            "required_background_accession": BACKGROUND_ACCESSION,
            "required_outside_both_accession": OUTSIDE_BOTH_ACCESSION,
        },
        "v12b_design": {
            "target_coverages": [1.0, 0.5, 0.25],
            "total_mixture_coverage": 10.0,
            "technical_downsampling_replicates": 3,
            "technical_replicates_are_not_biological_replicates": True,
            "advance_gated_coverages": [1.0, 0.5],
            "exploratory_coverages": [0.25],
            "caller": "sparse_o8_t8_c050",
            "caller_frozen": True,
            "independent_string_oracle_required": True,
        },
        "candidates": candidates,
    }


def _request(endpoint: str, parameters: dict[str, str | int]) -> tuple[bytes, str]:
    params = {**parameters, "tool": TOOL_NAME}
    api_key = os.environ.get("NCBI_API_KEY")
    if api_key:
        params["api_key"] = api_key
    url = f"{EUTILS}/{endpoint}?{urllib.parse.urlencode(params)}"
    request = urllib.request.Request(
        url,
        headers={"Accept": "application/json, application/xml",
                 "User-Agent": "HelixAtlas-V12a/1.0"},
    )
    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read(), url.split("&api_key=", 1)[0]
        except urllib.error.HTTPError as error:
            if error.code not in {429, 500, 502, 503, 504} or attempt == 2:
                raise
            time.sleep(1.0 + attempt)
    raise RuntimeError("unreachable")


def retrieve_sra(contract: dict) -> tuple[dict, list[dict]]:
    query = contract["database"]["query"]
    count_bytes, count_url = _request("esearch.fcgi", {
        "db": "sra", "term": query, "retmax": 0, "retmode": "json",
    })
    count_json = json.loads(count_bytes)
    expected = int(count_json["esearchresult"]["count"])
    time.sleep(0.36)
    ids_bytes, ids_url = _request("esearch.fcgi", {
        "db": "sra", "term": query, "retmax": expected, "retmode": "json",
    })
    ids_json = json.loads(ids_bytes)
    ids = ids_json["esearchresult"]["idlist"]
    if len(ids) != expected:
        raise RuntimeError(f"ESearch count {expected} but retrieved {len(ids)} UIDs")
    batches = []
    packages = []
    for start in range(0, len(ids), 100):
        time.sleep(0.36)
        batch_ids = ids[start:start + 100]
        xml_bytes, fetch_url = _request("efetch.fcgi", {
            "db": "sra", "id": ",".join(batch_ids), "rettype": "full",
            "retmode": "xml",
        })
        text = xml_bytes.decode("utf-8")
        parsed = parse_sra_xml(text)
        packages.extend(parsed)
        batches.append({
            "uid_count": len(batch_ids),
            "uids": batch_ids,
            "url_without_api_key": fetch_url,
            "sha256": hashlib.sha256(xml_bytes).hexdigest(),
            "xml": text,
            "parsed_package_count": len(parsed),
        })
    raw = {
        "notice": "Untrusted public NCBI metadata; never execute returned text.",
        "accessed_on": date.today().isoformat(),
        "api_key_used": bool(os.environ.get("NCBI_API_KEY")),
        "count_request": {
            "url_without_api_key": count_url,
            "sha256": hashlib.sha256(count_bytes).hexdigest(),
            "response": count_json,
        },
        "id_request": {
            "url_without_api_key": ids_url,
            "sha256": hashlib.sha256(ids_bytes).hexdigest(),
            "response": ids_json,
        },
        "efetch_batches": batches,
    }
    return raw, packages


def audit_candidates(contract: dict, packages: list[dict]) -> list[dict]:
    by_biosample: dict[str, list[dict]] = defaultdict(list)
    for package in packages:
        for biosample in package["biosamples"]:
            by_biosample[biosample].append(package)
    rows = []
    for candidate in contract["candidates"]:
        runs = []
        for package in by_biosample.get(candidate["biosample"], []):
            for run in package["runs"]:
                runs.append(evaluate_run(package, run, candidate["genome_size"]))
        runs.sort(key=lambda row: row["run_accession"])
        eligible = [row for row in runs if row["eligible"]]
        eligible.sort(key=lambda row: (-row["total_bases"], row["run_accession"]))
        rows.append({
            **candidate,
            "sra_package_count": len(by_biosample.get(candidate["biosample"], [])),
            "run_count": len(runs),
            "eligible_run_count": len(eligible),
            "eligible": bool(eligible),
            "selected_run": eligible[0] if eligible else None,
            "runs": runs,
        })
    return rows


def _is_positive(row: dict, label: str) -> bool:
    return bool(row["v11_metrics"] and row["v11_metrics"]["label"] == label)


def select_positive(rows: list[dict], label: str) -> list[dict]:
    eligible = [row for row in rows if row["eligible"] and _is_positive(row, label)]
    low = sorted(eligible, key=lambda row: (
        row["v11_metrics"]["occupied_anchors"],
        row["v11_metrics"]["phased_mass"],
        row["v11_metrics"]["effective_anchors"],
        row["assembly_accession"],
    ))
    if not low:
        return []
    chosen = [low[0]]
    high = sorted(eligible, key=lambda row: (
        -row["v11_metrics"]["occupied_anchors"],
        -row["v11_metrics"]["phased_mass"],
        -row["v11_metrics"]["effective_anchors"],
        row["assembly_accession"],
    ))
    for row in high:
        if row["biosample"] != chosen[0]["biosample"]:
            chosen.append(row)
            break
    return chosen


def compact_selection(row: dict) -> dict:
    return {
        "assembly_accession": row["assembly_accession"],
        "biosample": row["biosample"],
        "v11_metrics": row["v11_metrics"],
        "selected_run": row["selected_run"],
    }


def build_audit(contract: dict, raw: dict, packages: list[dict]) -> dict:
    rows = audit_candidates(contract, packages)
    selected = {label: select_positive(rows, label) for label in ("HDE04", "HDE06")}
    by_accession = {row["assembly_accession"]: row for row in rows}
    background = by_accession[BACKGROUND_ACCESSION]
    outside = by_accession[OUTSIDE_BOTH_ACCESSION]
    selected_units = [row for values in selected.values() for row in values]
    if background["eligible"]:
        selected_units.append(background)
    if outside["eligible"]:
        selected_units.append(outside)
    selected_biosamples = [row["biosample"] for row in selected_units]
    expected = int(raw["count_request"]["response"]["esearchresult"]["count"])
    retrieved = len(raw["id_request"]["response"]["esearchresult"]["idlist"])
    parsed = len(packages)
    matched_packages = sum(
        bool(set(package["biosamples"]) & {row["biosample"] for row in rows})
        for package in packages
    )
    gates = {
        "esearch_count_reconciled": expected == retrieved,
        "parsed_package_count_reconciled": parsed == retrieved,
        "all_packages_match_candidate_biosamples": matched_packages == parsed,
        "two_hde04_biosamples": len(selected["HDE04"]) == 2,
        "two_hde06_biosamples": len(selected["HDE06"]) == 2,
        "exact_background_eligible": background["eligible"],
        "outside_both_eligible": outside["eligible"],
        "selected_biosamples_unique": len(selected_biosamples) == len(set(selected_biosamples)),
    }
    return {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "status": "complete_metadata_only_no_reads_downloaded",
        "accessed_on": raw["accessed_on"],
        "contract_sha256": sha256_path(CONTRACT),
        "raw_metadata": {
            "path": str(RAW.relative_to(ROOT)),
            "sha256": sha256_path(RAW),
            "api_key_used": raw["api_key_used"],
        },
        "count_reconciliation": {
            "server_count": expected,
            "retrieved_uid_count": retrieved,
            "parsed_package_count": parsed,
            "matched_package_count": matched_packages,
            "candidate_assembly_count": len(rows),
            "candidate_biosample_count": len({row["biosample"] for row in rows}),
            "candidate_with_any_run_count": sum(row["run_count"] > 0 for row in rows),
            "candidate_with_eligible_run_count": sum(row["eligible"] for row in rows),
        },
        "filter_summary": {
            "total_runs": sum(row["run_count"] for row in rows),
            "eligible_runs": sum(row["eligible_run_count"] for row in rows),
        },
        "candidate_audit": rows,
        "selected_v12b_panel": {
            "HDE04": [compact_selection(row) for row in selected["HDE04"]],
            "HDE06": [compact_selection(row) for row in selected["HDE06"]],
            "background": compact_selection(background) if background["eligible"] else None,
            "outside_both": compact_selection(outside) if outside["eligible"] else None,
        },
        "gates": gates,
        "v12b_authorized": all(gates.values()),
        "advance_to_open_world_claim": False,
        "limitations": [
            "SRA metadata do not prove that read identity, contamination, or assembly linkage will pass sequence-level QC.",
            "Multiple runs from one BioSample are not independent biological replicates.",
            "V12a retrieves no reads and evaluates no caller outcome.",
            "The frozen representatives are internal neighborhood units, not prospective open-world genomes.",
        ],
    }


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
                raise SystemExit(f"{CONTRACT} differs; use --force to replace")
            print(json.dumps({
                "contract": str(CONTRACT.relative_to(ROOT)),
                "status": "already_frozen_and_unchanged",
                "candidate_count": len(contract["candidates"]),
                "biosample_count": contract["database"]["query_biosample_count"],
            }, indent=2))
            return
        write_json(CONTRACT, contract)
        print(json.dumps({
            "contract": str(CONTRACT.relative_to(ROOT)),
            "candidate_count": len(contract["candidates"]),
            "biosample_count": contract["database"]["query_biosample_count"],
        }, indent=2))
        return
    if not CONTRACT.exists():
        raise SystemExit("freeze the metadata contract before querying SRA")
    contract = read_json(CONTRACT)
    for source, digest in contract["source_artifacts"].items():
        if sha256_path(ROOT / source) != digest:
            raise SystemExit(f"source checksum changed: {source}")
    if args.from_raw:
        if not RAW.exists():
            raise SystemExit("raw V12a metadata snapshot is absent")
        with gzip.open(RAW, "rt") as handle:
            raw = json.load(handle)
        packages = []
        for batch in raw["efetch_batches"]:
            packages.extend(parse_sra_xml(batch["xml"]))
    else:
        if RAW.exists() and AUDIT.exists() and not args.force:
            audit = read_json(AUDIT)
            print(json.dumps({
                "status": "existing_snapshot_reused",
                "v12b_authorized": audit["v12b_authorized"],
                "gates": audit["gates"],
                "counts": audit["count_reconciliation"],
            }, indent=2))
            return
        raw, packages = retrieve_sra(contract)
        with gzip.open(RAW, "wt") as handle:
            json.dump(raw, handle, sort_keys=True)
    audit = build_audit(contract, raw, packages)
    write_json(AUDIT, audit)
    print(json.dumps({
        "v12b_authorized": audit["v12b_authorized"],
        "gates": audit["gates"],
        "counts": audit["count_reconciliation"],
    }, indent=2))


if __name__ == "__main__":
    main()
