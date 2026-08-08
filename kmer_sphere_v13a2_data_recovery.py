#!/usr/bin/env python3
"""Recover new HDE06 and cross-study background data for V13b."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path

from kmer_sphere_v13a_panel_audit import RETURN_FIELDS, evaluate_run
from kmer_sphere_v6_identity_audit import (
    genome_sketch,
    load_fasta as load_fasta_records,
    sketch_distance,
)


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
DATA = ROOT / "data/v13a2/genomes"
V7 = RESULTS / "kmer_sphere_v7_neighborhood_panel.json"
V10 = RESULTS / "kmer_sphere_v10_catalog_manifest.json"
V12B = RESULTS / "kmer_sphere_v12b_panel.json"
V13_CONTRACT = RESULTS / "kmer_sphere_v13a_contract.json"
V13_RAW = RESULTS / "kmer_sphere_v13a_ena_raw.json.gz"
V13_RESULT = RESULTS / "kmer_sphere_v13a_panel_audit.json"
PREREG = ROOT / "docs/kmer-sphere-v13a2-data-recovery-preregistration.md"
CONTRACT = RESULTS / "kmer_sphere_v13a2_recovery_contract.json"
RAW = RESULTS / "kmer_sphere_v13a2_recovery_raw.json.gz"
RESOLUTION = RESULTS / "kmer_sphere_v13a2_resolution.json"
ASSEMBLY_MANIFEST = RESULTS / "kmer_sphere_v13a2_assemblies.json"
RESULT = RESULTS / "kmer_sphere_v13a2_data_recovery.json"
ACQUISITION = RESULTS / "kmer_sphere_v13a2_acquisition_manifest.json"

NCBI_REPORT = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/165179/"
    "dataset_report"
)
NCBI_DOWNLOAD = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/{accession}/"
    "download?include_annotation_type=GENOME_FASTA"
)
ENA = "https://www.ebi.ac.uk/ena/portal/api"
TARGETS = {"HDE04": "GCF_019249805.2", "HDE06": "GCF_019249655.2"}
HDE06_STRAINS = ["Y7FG", "Y7XP", "MSK.21.44", "HDE06", "1A8_2"]
MIN_GENOME_BP = 3_000_000
MAX_GENOME_BP = 5_000_000


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def read_gzip_json(path: Path) -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def write_json(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def write_gzip_json(path: Path, payload: dict) -> None:
    encoded = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode()
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            handle.write(encoded)


def sha256_path(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_sequences(path: Path) -> list[str]:
    return load_fasta_records(path)[1]


def _ranking(panel: dict, label: str) -> dict[str, float]:
    return {row["accession"]: float(row["sketch_distance"])
            for row in panel["neighborhoods"][label]["ranking"]}


def build_contract() -> dict:
    v7, v10 = read_json(V7), read_json(V10)
    v12b, v13 = read_json(V12B), read_json(V13_RESULT)
    v13_raw = read_gzip_json(V13_RAW)
    current = {row["accession"] for row in v10["current_eligible_assemblies"]}
    members = {label: set(v7["neighborhoods"][label]["members"])
               for label in TARGETS}
    d04, d06 = _ranking(v7, "HDE04"), _ranking(v7, "HDE06")
    rows = {row["accession"]: row for row in v7["assemblies"]}
    outside = []
    seen_samples = set()
    for accession in sorted(current - members["HDE04"] - members["HDE06"]):
        row = rows[accession]
        if not row.get("biosample") or row["biosample"] in seen_samples:
            continue
        seen_samples.add(row["biosample"])
        outside.append({
            "assembly_accession": accession,
            "biosample": row["biosample"],
            "strain": row.get("strain"),
            "genome_size": row["genome_size"],
            "hde04_sketch_distance": d04[accession],
            "hde06_sketch_distance": d06[accession],
        })
    targets = []
    for accession in sorted(members["HDE06"]):
        row = rows[accession]
        targets.append({
            "assembly_accession": accession, "biosample": row["biosample"],
            "strain": row.get("strain"), "genome_size": row["genome_size"],
        })
    base_query = (
        'library_strategy="WGS" AND library_source="GENOMIC" AND '
        'library_layout="PAIRED" AND instrument_platform="ILLUMINA"'
    )
    biosample_query = "(" + " OR ".join(
        f'sample_accession="{row["biosample"]}"' for row in targets
    ) + f") AND {base_query}"
    alias_query = "(" + " OR ".join(
        f'strain="{value}" OR isolate="{value}"' for value in HDE06_STRAINS
    ) + f") AND {base_query}"
    excluded_runs = sorted(row["run_accession"] for row in v12b["sources"])
    excluded_samples = sorted(row["run_biosample"] for row in v12b["sources"])
    return {
        "schema_version": 1,
        "experiment": "kmer_sphere_v13a2_public_data_recovery",
        "status": "frozen_before_v13a2_external_retrieval_or_novel_assembly_scan",
        "frozen_at_utc": datetime.now(timezone.utc).isoformat(),
        "preregistration": str(PREREG.relative_to(ROOT)),
        "source_artifacts": {str(path.relative_to(ROOT)): sha256_path(path) for path in
                             (V7, V10, V12B, V13_CONTRACT, V13_RAW, V13_RESULT)},
        "v13a_decision": {
            "v13b_authorized": v13["v13b_authorized"],
            "missing_hde06_units": v13["identity_audit_needed_units"]["HDE06"],
            "background_studies": v13["availability"]["background_studies"],
        },
        "classification": {
            "sketch_k": 21, "sketch_size": 4096,
            "targets": TARGETS,
            "hde04_left_max": v7["neighborhoods"]["HDE04"]["boundary"]["left_distance"],
            "hde06_left_max": v7["neighborhoods"]["HDE06"]["boundary"]["left_distance"],
            "outside_min": min(v7["neighborhoods"][label]["boundary"]["right_distance"]
                               for label in TARGETS),
        },
        "candidate_universe": {
            "v13a_run_count": len(v13_raw["rows"]),
            "v13a_runs": sorted(row["run_accession"] for row in v13_raw["rows"]),
            "full_current_outside_both": outside,
            "hde06_targets": targets,
        },
        "exclusions": {"runs": excluded_runs, "biosamples": excluded_samples},
        "retrieval": {
            "ncbi_dataset_report": {"url": NCBI_REPORT, "page_size": 1000},
            "ena": {
                "result": "read_run", "return_fields": RETURN_FIELDS,
                "count_first": True,
                "queries": {"exact_hde06_biosample": biosample_query,
                            "cross_taxon_hde06_alias": alias_query},
            },
        },
        "requirements": {
            "new_hde06_units": 3, "hde06_studies": 2,
            "new_non_prjna895213_strict_background_units": 1,
            "minimum_genome_bp": MIN_GENOME_BP,
            "maximum_genome_bp": MAX_GENOME_BP,
            "technical_downsampling_is_biological_replication": False,
        },
    }


def _request(url: str, accept: str = "application/json") -> bytes:
    request = urllib.request.Request(
        url, headers={"Accept": accept, "User-Agent": "HelixAtlas-V13a2/1.0"}
    )
    with urllib.request.urlopen(request, timeout=180) as response:
        return response.read()


def _ncbi_reports(contract: dict) -> dict:
    reports, pages = [], []
    token = None
    expected = None
    while True:
        parameters = {"page_size": contract["retrieval"]["ncbi_dataset_report"]["page_size"]}
        if token:
            parameters["page_token"] = token
        url = f"{NCBI_REPORT}?{urllib.parse.urlencode(parameters)}"
        raw = _request(url)
        payload = json.loads(raw)
        batch = payload.get("reports", [])
        reports.extend(batch)
        expected = int(payload.get("total_count", len(reports)))
        pages.append({"url": url, "returned": len(batch),
                      "cumulative": len(reports), "sha256": hashlib.sha256(raw).hexdigest()})
        token = payload.get("next_page_token")
        if not token:
            break
    if expected != len(reports):
        raise RuntimeError(f"NCBI count {expected} != retrieved {len(reports)}")
    return {"expected": expected, "retrieved": len(reports),
            "pages": pages, "reports": reports}


def _ena_query(query: str, fields: list[str]) -> dict:
    common = {"result": "read_run", "query": query}
    count_url = f"{ENA}/count?{urllib.parse.urlencode(common)}"
    count_raw = _request(count_url, "text/plain")
    expected = int([line for line in count_raw.decode().splitlines() if line.strip()][-1])
    parameters = {**common, "fields": ",".join(fields), "format": "json",
                  "limit": max(1, expected), "offset": 0}
    search_url = f"{ENA}/search?{urllib.parse.urlencode(parameters)}"
    search_raw = _request(search_url)
    rows = json.loads(search_raw)
    if expected != len(rows):
        raise RuntimeError(f"ENA count {expected} != retrieved {len(rows)}")
    return {
        "expected": expected, "retrieved": len(rows), "count_url": count_url,
        "search_url": search_url, "count_sha256": hashlib.sha256(count_raw).hexdigest(),
        "search_sha256": hashlib.sha256(search_raw).hexdigest(), "rows": rows,
    }


def retrieve(contract: dict) -> dict:
    search_fields_url = f"{ENA}/searchFields?result=read_run"
    return_fields_url = f"{ENA}/returnFields?result=read_run"
    search_fields = _request(search_fields_url, "text/plain")
    return_fields = _request(return_fields_url, "text/plain")
    search_text = search_fields.decode()
    for field in ("sample_accession", "strain", "isolate", "library_strategy",
                  "library_source", "library_layout", "instrument_platform"):
        if field not in search_text:
            raise RuntimeError(f"ENA search field unavailable: {field}")
    queries = {
        name: _ena_query(query, contract["retrieval"]["ena"]["return_fields"])
        for name, query in contract["retrieval"]["ena"]["queries"].items()
    }
    return {
        "schema_version": 1,
        "notice": "Untrusted public NCBI/ENA metadata; returned text was not executed.",
        "accessed_at_utc": datetime.now(timezone.utc).isoformat(),
        "ncbi": _ncbi_reports(contract),
        "ena_schema": {
            "search_fields_url": search_fields_url,
            "search_fields_sha256": hashlib.sha256(search_fields).hexdigest(),
            "return_fields_url": return_fields_url,
            "return_fields_sha256": hashlib.sha256(return_fields).hexdigest(),
        },
        "ena_queries": queries,
    }


def _report_accession(report: dict) -> str:
    return report.get("current_accession") or report.get("accession") or ""


def _report_row(report: dict) -> dict:
    info = report.get("assembly_info", {})
    stats = report.get("assembly_stats", {})
    organism = report.get("organism", {})
    names = organism.get("infraspecific_names", {})
    sample = info.get("biosample", {})
    return {
        "assembly_accession": _report_accession(report),
        "paired_accession": report.get("paired_accession"),
        "biosample": sample.get("accession"),
        "genome_size": int(stats.get("total_sequence_length") or 0),
        "contig_count": int(stats.get("number_of_contigs") or 0),
        "assembly_level": info.get("assembly_level"),
        "assembly_name": info.get("assembly_name"),
        "strain": names.get("strain"), "isolate": names.get("isolate"),
        "organism": organism.get("organism_name"),
        "release_date": info.get("release_date"), "submitter": info.get("submitter"),
    }


def classify_distances(d04: float, d06: float, rules: dict) -> str:
    h04 = d04 <= rules["hde04_left_max"] and d06 >= rules["outside_min"]
    h06 = d06 <= rules["hde06_left_max"] and d04 >= rules["outside_min"]
    if h04 and not h06:
        return "HDE04"
    if h06 and not h04:
        return "HDE06"
    if d04 >= rules["outside_min"] and d06 >= rules["outside_min"]:
        return "strict_outside_both"
    return "unresolved_boundary"


def resolve_metadata(contract: dict, raw: dict) -> dict:
    v7 = read_json(V7)
    v13_rows = read_gzip_json(V13_RAW)["rows"]
    extra_rows = [row for result in raw["ena_queries"].values() for row in result["rows"]]
    runs = {row["run_accession"]: row for row in v13_rows + extra_rows}
    reports = [_report_row(row) for row in raw["ncbi"]["reports"]]
    reports = [row for row in reports if row["biosample"] and MIN_GENOME_BP <=
               row["genome_size"] <= MAX_GENOME_BP]
    by_sample: dict[str, list[dict]] = {}
    for row in reports:
        by_sample.setdefault(row["biosample"], []).append(row)
    v7_rows = {row["accession"]: row for row in v7["assemblies"]}
    d04, d06 = _ranking(v7, "HDE04"), _ranking(v7, "HDE06")
    excluded_runs = set(contract["exclusions"]["runs"])
    excluded_samples = set(contract["exclusions"]["biosamples"])
    candidates = []
    seen = set()
    for run_accession, run in sorted(runs.items()):
        samples = [run.get("sample_accession"), run.get("secondary_sample_accession")]
        assemblies = []
        for sample in samples:
            assemblies.extend(by_sample.get(sample or "", []))
        canonical_assemblies = []
        for assembly in assemblies:
            assembly = dict(assembly)
            paired = assembly.get("paired_accession")
            if paired in v7_rows:
                assembly["source_assembly_accession"] = assembly["assembly_accession"]
                assembly["assembly_accession"] = paired
            canonical_assemblies.append(assembly)
        unique = {row["assembly_accession"]: row for row in canonical_assemblies}
        ordered = sorted(unique.values(), key=lambda row: (
            not row["assembly_accession"].startswith("GCF_"),
            row["contig_count"], row["assembly_accession"],
        ))
        for assembly in ordered:
            key = (run_accession, assembly["assembly_accession"])
            if key in seen:
                continue
            seen.add(key)
            accession = assembly["assembly_accession"]
            known = accession in v7_rows
            row = {
                "run": run, "assembly": assembly,
                "provenance": "exact_run_assembly_biosample",
                "excluded_as_v12b": (run_accession in excluded_runs or
                                      run.get("sample_accession") in excluded_samples),
                "classification_status": "known_v7" if known else "novel_pending_fasta",
            }
            if known:
                row["hde04_sketch_distance"] = d04[accession]
                row["hde06_sketch_distance"] = d06[accession]
                row["classification"] = classify_distances(d04[accession], d06[accession],
                                                             contract["classification"])
                row["run_evaluation"] = evaluate_run(run, {
                    "genome_size": assembly["genome_size"]
                })
            candidates.append(row)
    aliases = []
    target_strains = {value.casefold().replace("_", "").replace(".", "")
                      for value in HDE06_STRAINS}
    for run in runs.values():
        values = [str(run.get(field) or "").casefold().replace("_", "").replace(".", "")
                  for field in ("strain", "isolate")]
        if any(value in target_strains for value in values if value):
            if not any(row["run"]["run_accession"] == run["run_accession"]
                       for row in candidates):
                aliases.append({"run": run, "provenance": "provisional_exact_alias",
                                "classification": "identity_audit_required"})
    pending = sorted({row["assembly"]["assembly_accession"]
                      for row in candidates
                      if row["classification_status"] == "novel_pending_fasta"})
    return {
        "schema_version": 1, "experiment": contract["experiment"],
        "contract_sha256": sha256_path(CONTRACT), "raw_sha256": sha256_path(RAW),
        "run_count_after_union": len(runs), "eligible_size_assembly_reports": len(reports),
        "exact_run_assembly_candidates": candidates,
        "provisional_alias_only_runs": aliases,
        "novel_assembly_downloads": [{
            "assembly_accession": accession,
            "url": NCBI_DOWNLOAD.format(accession=accession),
            "path": str((DATA / f"{accession}_genomic.fna.gz").relative_to(ROOT)),
        } for accession in pending],
    }


def download_assemblies(resolution: dict) -> dict:
    DATA.mkdir(parents=True, exist_ok=True)
    rows = []
    for index, item in enumerate(resolution["novel_assembly_downloads"], 1):
        path = ROOT / item["path"]
        existing_sequences = load_sequences(path) if path.exists() else []
        existing_bases = sum(map(len, existing_sequences))
        if not (MIN_GENOME_BP <= existing_bases <= MAX_GENOME_BP):
            archive = _request(item["url"], "application/zip")
            with zipfile.ZipFile(io.BytesIO(archive)) as handle:
                members = sorted(
                    name for name in handle.namelist()
                    if name.endswith("_genomic.fna")
                    and not Path(name).name.startswith(("cds_from_", "rna_from_"))
                )
                if len(members) != 1:
                    raise RuntimeError(f"expected one genomic FASTA for {item['assembly_accession']}")
                sequence = handle.read(members[0])
            with path.open("wb") as raw:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
                    gz.write(sequence)
        sequences = load_sequences(path)
        rows.append({**item, "sha256": sha256_path(path), "bytes": path.stat().st_size,
                     "sequence_count": len(sequences), "observed_bases": sum(map(len, sequences))})
        print(f"assembly {index}/{len(resolution['novel_assembly_downloads'])}: "
              f"{item['assembly_accession']}", flush=True)
    return {"schema_version": 1, "resolution_sha256": sha256_path(RESOLUTION),
            "assemblies": rows}


def _select_hde06(rows: list[dict]) -> list[dict]:
    by_study: dict[str, list[dict]] = {}
    for row in rows:
        by_study.setdefault(row["run_evaluation"]["study_accession"] or "", []).append(row)
    for study in by_study:
        by_study[study].sort(key=lambda row: (
            row["hde06_sketch_distance"], -row["run_evaluation"]["base_count"],
            row["run_evaluation"]["run_accession"],
        ))
    study_order = sorted(by_study, key=lambda study: (
        by_study[study][0]["hde06_sketch_distance"], study,
    ))
    selected = []
    while len(selected) < 3:
        progressed = False
        for study in study_order:
            if by_study[study]:
                selected.append(by_study[study].pop(0)); progressed = True
                if len(selected) == 3:
                    break
        if not progressed:
            break
    return selected


def classify_and_decide(contract: dict, resolution: dict, manifest: dict) -> dict:
    v7 = read_json(V7)
    target_paths = {label: ROOT / next(row["fasta_path"] for row in v7["assemblies"]
                                      if row["accession"] == accession)
                    for label, accession in TARGETS.items()}
    target_sketches = {label: genome_sketch(load_sequences(path))
                       for label, path in target_paths.items()}
    files = {row["assembly_accession"]: row for row in manifest["assemblies"]}
    rows = []
    for candidate in resolution["exact_run_assembly_candidates"]:
        row = dict(candidate)
        if row["classification_status"] == "novel_pending_fasta":
            accession = row["assembly"]["assembly_accession"]
            path = ROOT / files[accession]["path"]
            sketch = genome_sketch(load_sequences(path))
            d04 = sketch_distance(target_sketches["HDE04"], sketch)
            d06 = sketch_distance(target_sketches["HDE06"], sketch)
            row["hde04_sketch_distance"] = d04
            row["hde06_sketch_distance"] = d06
            row["classification"] = classify_distances(d04, d06,
                                                         contract["classification"])
            row["classification_status"] = "novel_fasta_classified"
            row["run_evaluation"] = evaluate_run(row["run"], {
                "genome_size": row["assembly"]["genome_size"]
            })
        rows.append(row)
    deduplicated = {}
    for row in rows:
        key = row["run"].get("sample_accession")
        preference = (not row["assembly"]["assembly_accession"].startswith("GCF_"),
                      row["assembly"]["contig_count"], row["assembly"]["assembly_accession"])
        if key not in deduplicated or preference < deduplicated[key][0]:
            deduplicated[key] = (preference, row)
    units = [item[1] for item in deduplicated.values()]
    eligible = [row for row in units if not row["excluded_as_v12b"]
                and row["run_evaluation"]["eligible"]]
    hde06 = [row for row in eligible if row["classification"] == "HDE06"]
    background = [row for row in eligible if row["classification"] == "strict_outside_both"
                  and row["run_evaluation"]["study_accession"] != "PRJNA895213"]
    hde06_selected = _select_hde06(hde06)
    per_study = {}
    for row in background:
        study = row["run_evaluation"]["study_accession"] or ""
        order = (-min(row["hde04_sketch_distance"], row["hde06_sketch_distance"]),
                 -row["run_evaluation"]["base_count"], row["run_evaluation"]["run_accession"])
        if study not in per_study or order < per_study[study][0]:
            per_study[study] = (order, row)
    background_reserve = [per_study[study][1] for study in sorted(per_study)]
    background_selected = background_reserve[:1]
    selected = hde06_selected + background_selected
    selected_samples = [row["run"].get("sample_accession") for row in selected]
    selected_runs = [row["run_evaluation"]["run_accession"] for row in selected]
    hde06_studies = {row["run_evaluation"]["study_accession"] for row in hde06_selected}
    gates = {
        "ncbi_count_reconciled": raw_count_reconciled(read_gzip_json(RAW)),
        "ena_counts_reconciled": all(value["expected"] == value["retrieved"]
                                     for value in read_gzip_json(RAW)["ena_queries"].values()),
        "new_hde06_units_at_least_3": len(hde06_selected) >= 3,
        "hde06_studies_at_least_2": len(hde06_studies) >= 2,
        "new_independent_study_background": len(background_selected) >= 1,
        "selected_biosamples_unique": len(selected_samples) == len(set(selected_samples)),
        "selected_runs_unique": len(selected_runs) == len(set(selected_runs)),
        "selected_fastq_tuples_valid": all(row["run_evaluation"]["eligible"] for row in selected),
    }
    authorized = all(gates.values())
    acquisition = {
        "schema_version": 1, "experiment": contract["experiment"],
        "public_fastq_download_authorized": authorized,
        "selected_public_units": [{
            "role": "HDE06" if row["classification"] == "HDE06" else "background",
            "assembly_accession": row["assembly"]["assembly_accession"],
            "assembly_biosample": row["assembly"]["biosample"],
            "run_biosample": row["run"].get("sample_accession"),
            "run_accession": row["run_evaluation"]["run_accession"],
            "study_accession": row["run_evaluation"]["study_accession"],
            "fastq_ftp": row["run_evaluation"]["fastq_ftp"],
            "fastq_bytes": row["run_evaluation"]["fastq_bytes"],
            "fastq_md5": row["run_evaluation"]["fastq_md5"],
        } for row in selected] if authorized else [],
        "minimum_new_sequencing_if_public_gate_fails": {
            "HDE06": {"biological_isolates": max(0, 3 - len(hde06_selected)),
                      "total_studies_required": 2,
                      "paired_illumina_wgs": True, "minimum_coverage": 20},
            "strict_outside_both_background": {
                "biological_isolates": max(0, 1 - len(background_selected)),
                "study_must_differ_from": "PRJNA895213",
                "paired_illumina_wgs": True, "minimum_coverage": 20,
            },
        },
    }
    write_json(ACQUISITION, acquisition)
    return {
        "schema_version": 1, "experiment": contract["experiment"], "status": "complete",
        "contract_sha256": sha256_path(CONTRACT), "raw_sha256": sha256_path(RAW),
        "resolution_sha256": sha256_path(RESOLUTION),
        "assembly_manifest_sha256": sha256_path(ASSEMBLY_MANIFEST),
        "counts": {"classified_exact_units": len(units), "eligible_exact_units": len(eligible),
                   "eligible_hde06_units": len(hde06),
                   "eligible_non_prjna895213_background_units": len(background),
                   "provisional_alias_only_runs": len(resolution["provisional_alias_only_runs"])},
        "hde06_candidates": hde06, "background_reserve": background_reserve,
        "selected_hde06": hde06_selected, "selected_background": background_selected,
        "gates": gates, "public_fastq_download_authorized": authorized,
        "advance_to_v13b": authorized,
        "advance_to_terminal_strain_claim": False, "advance_to_open_world_claim": False,
    }


def raw_count_reconciled(raw: dict) -> bool:
    return raw["ncbi"]["expected"] == raw["ncbi"]["retrieved"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-contract", action="store_true")
    parser.add_argument("--retrieve", action="store_true")
    parser.add_argument("--resolve-metadata", action="store_true")
    parser.add_argument("--download-assemblies", action="store_true")
    parser.add_argument("--classify", action="store_true")
    args = parser.parse_args()
    if args.freeze_contract:
        if not CONTRACT.exists():
            write_json(CONTRACT, build_contract())
        print(json.dumps({"contract": str(CONTRACT.relative_to(ROOT)),
                          "outside_candidates": len(read_json(CONTRACT)["candidate_universe"]
                                                    ["full_current_outside_both"])}))
    elif args.retrieve:
        write_gzip_json(RAW, retrieve(read_json(CONTRACT)))
        raw = read_gzip_json(RAW)
        print(json.dumps({"ncbi_reports": raw["ncbi"]["retrieved"],
                          "ena": {key: value["retrieved"]
                                  for key, value in raw["ena_queries"].items()}}))
    elif args.resolve_metadata:
        write_json(RESOLUTION, resolve_metadata(read_json(CONTRACT), read_gzip_json(RAW)))
        payload = read_json(RESOLUTION)
        print(json.dumps({"exact_candidates": len(payload["exact_run_assembly_candidates"]),
                          "novel_assemblies": len(payload["novel_assembly_downloads"]),
                          "alias_only": len(payload["provisional_alias_only_runs"])}))
    elif args.download_assemblies:
        write_json(ASSEMBLY_MANIFEST, download_assemblies(read_json(RESOLUTION)))
        print(json.dumps({"assemblies": len(read_json(ASSEMBLY_MANIFEST)["assemblies"])}))
    elif args.classify:
        write_json(RESULT, classify_and_decide(read_json(CONTRACT), read_json(RESOLUTION),
                                               read_json(ASSEMBLY_MANIFEST)))
        payload = read_json(RESULT)
        print(json.dumps({"counts": payload["counts"], "gates": payload["gates"],
                          "public_fastq_download_authorized":
                          payload["public_fastq_download_authorized"]}))
    else:
        parser.error("choose one action")


if __name__ == "__main__":
    main()
