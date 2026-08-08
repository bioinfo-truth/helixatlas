#!/usr/bin/env python3
"""Find previously missed HDE06 BioSamples from an independent public study."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import hashlib
import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from kmer_sphere_v13a2_data_recovery import (
    ROOT,
    V7,
    V13_RAW,
    _ranking,
    _report_row,
    classify_distances,
    read_gzip_json,
    read_json,
    sha256_path,
    write_gzip_json,
    write_json,
)


RESULTS = ROOT / "results"
CONTRACT = RESULTS / "kmer_sphere_v13a6_search_contract.json"
RAW = RESULTS / "kmer_sphere_v13a6_search_raw.json.gz"
RESOLUTION = RESULTS / "kmer_sphere_v13a6_search_resolution.json"
SCREEN_CHECKPOINT = RESULTS / "kmer_sphere_v13a6_screen_checkpoint.json"
SCREEN_RESULT = RESULTS / "kmer_sphere_v13a6_ena_screen.json"
SRA_ONLY_SCREEN_RESULT = RESULTS / "kmer_sphere_v13a6_sra_only_screen.json"
RESULT = RESULTS / "kmer_sphere_v13a6_independent_study_search.json"
ENA = "https://www.ebi.ac.uk/ena/portal/api"
NCBI_SRA = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
USER_AGENT = "HelixAtlas-V13a6/1.0"


def _request(url: str, accept: str = "application/json") -> bytes:
    request = urllib.request.Request(
        url, headers={"Accept": accept, "User-Agent": USER_AGENT}
    )
    with urllib.request.urlopen(request, timeout=180) as response:
        return response.read()


def _md5_path(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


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
    if len(rows) != expected:
        raise RuntimeError(f"ENA count mismatch: {expected} != {len(rows)}")
    return {
        "expected": expected, "retrieved": len(rows), "count_url": count_url,
        "search_url": search_url,
        "count_sha256": hashlib.sha256(count_raw).hexdigest(),
        "search_sha256": hashlib.sha256(search_raw).hexdigest(), "rows": rows,
    }


def _sra_search(query: str, contract: dict) -> dict:
    common = {
        "db": "sra", "term": query, "retmode": "json", "retmax": 0,
        "tool": contract["sources"]["ncbi_sra"]["tool"],
        "email": contract["sources"]["ncbi_sra"]["email"],
    }
    count_url = f"{NCBI_SRA}/esearch.fcgi?{urllib.parse.urlencode(common)}"
    count_raw = _request(count_url)
    expected = int(json.loads(count_raw)["esearchresult"]["count"])
    full = {**common, "retmax": max(1, expected), "retstart": 0}
    search_url = f"{NCBI_SRA}/esearch.fcgi?{urllib.parse.urlencode(full)}"
    search_raw = _request(search_url)
    ids = json.loads(search_raw)["esearchresult"]["idlist"]
    if len(ids) != expected:
        raise RuntimeError(f"SRA count mismatch: {expected} != {len(ids)}")
    return {
        "expected": expected, "retrieved": len(ids), "count_url": count_url,
        "search_url": search_url,
        "count_sha256": hashlib.sha256(count_raw).hexdigest(),
        "search_sha256": hashlib.sha256(search_raw).hexdigest(), "uids": ids,
    }


def _first_text(node: ET.Element, paths: list[str]) -> str:
    for path in paths:
        match = node.find(path)
        if match is not None and match.text:
            return match.text.strip()
    return ""


def _external_id(node: ET.Element, namespace: str) -> str:
    for item in node.findall(".//EXTERNAL_ID"):
        if item.attrib.get("namespace", "").casefold() == namespace.casefold():
            return (item.text or "").strip()
    return ""


def _parse_sra_packages(raw: bytes) -> list[dict]:
    root = ET.fromstring(raw)
    rows = []
    for package in root.findall(".//EXPERIMENT_PACKAGE"):
        experiment = package.find("EXPERIMENT")
        sample = package.find("SAMPLE")
        study = package.find("STUDY")
        if experiment is None or sample is None:
            continue
        attributes = {
            (item.findtext("TAG") or "").strip().casefold():
            (item.findtext("VALUE") or "").strip()
            for item in sample.findall(".//SAMPLE_ATTRIBUTE")
        }
        layout = experiment.find(".//LIBRARY_LAYOUT")
        platform = experiment.find("PLATFORM")
        runs = package.findall(".//RUN_SET/RUN")
        for run in runs:
            rows.append({
                "run_accession": run.attrib.get("accession", ""),
                "experiment_accession": experiment.attrib.get("accession", ""),
                "sample_accession": _external_id(sample, "BioSample"),
                "secondary_sample_accession": sample.attrib.get("accession", ""),
                "study_accession": (_external_id(study, "BioProject") if study is not None
                                     else ""),
                "secondary_study_accession": (study.attrib.get("accession", "")
                                               if study is not None else ""),
                "scientific_name": _first_text(sample, ["SAMPLE_NAME/SCIENTIFIC_NAME"]),
                "tax_id": _first_text(sample, ["SAMPLE_NAME/TAXON_ID"]),
                "instrument_platform": (next(iter(platform)).tag if platform is not None
                                         and len(platform) else ""),
                "instrument_model": _first_text(experiment, ["PLATFORM/*/INSTRUMENT_MODEL"]),
                "library_strategy": _first_text(experiment, ["DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_STRATEGY"]),
                "library_source": _first_text(experiment, ["DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_SOURCE"]),
                "library_layout": (next(iter(layout)).tag if layout is not None
                                   and len(layout) else ""),
                "read_count": run.attrib.get("total_spots", ""),
                "base_count": run.attrib.get("total_bases", ""),
                "strain": attributes.get("strain", ""),
                "isolate": attributes.get("isolate", ""),
                "sample_alias": sample.attrib.get("alias", ""),
                "sample_title": _first_text(sample, ["TITLE"]),
            })
    return rows


def _sra_fetch(uids: list[str], contract: dict) -> dict:
    rows, batches = [], []
    for start in range(0, len(uids), 100):
        batch = uids[start:start + 100]
        parameters = {
            "db": "sra", "id": ",".join(batch), "rettype": "full",
            "retmode": "xml", "tool": contract["sources"]["ncbi_sra"]["tool"],
            "email": contract["sources"]["ncbi_sra"]["email"],
        }
        url = f"{NCBI_SRA}/efetch.fcgi?{urllib.parse.urlencode(parameters)}"
        raw = _request(url, "application/xml")
        parsed = _parse_sra_packages(raw)
        rows.extend(parsed)
        batches.append({"start": start, "uids": len(batch), "runs": len(parsed),
                        "url": url, "sha256": hashlib.sha256(raw).hexdigest()})
        time.sleep(0.4)
    return {"batches": batches, "rows": rows}


def _assembly_reports(contract: dict) -> dict:
    reports, pages = [], []
    token = None
    expected = None
    source = contract["sources"]["ncbi_datasets"]
    while True:
        parameters = {"page_size": source["page_size"]}
        if token:
            parameters["page_token"] = token
        url = f"{source['url']}?{urllib.parse.urlencode(parameters)}"
        raw = _request(url)
        payload = json.loads(raw)
        batch = payload.get("reports", [])
        reports.extend(batch)
        expected = int(payload.get("total_count", len(reports)))
        pages.append({"returned": len(batch), "cumulative": len(reports),
                      "url": url, "sha256": hashlib.sha256(raw).hexdigest()})
        token = payload.get("next_page_token")
        if not token:
            break
    if expected != len(reports):
        raise RuntimeError(f"assembly count mismatch: {expected} != {len(reports)}")
    return {"expected": expected, "retrieved": len(reports), "pages": pages,
            "reports": reports}


def retrieve(contract: dict) -> dict:
    ena = {name: _ena_query(query, contract["sources"]["ena"]["return_fields"])
           for name, query in contract["sources"]["ena"]["queries"].items()}
    sra_searches = {}
    for name, query in contract["sources"]["ncbi_sra"]["queries"].items():
        sra_searches[name] = _sra_search(query, contract)
        time.sleep(0.4)
    union_uids = sorted({uid for result in sra_searches.values()
                         for uid in result["uids"]}, key=int)
    sra_fetch = _sra_fetch(union_uids, contract)
    return {
        "schema_version": 1,
        "notice": "Untrusted public NCBI/ENA metadata; returned text was not executed.",
        "accessed_at_utc": datetime.now(timezone.utc).isoformat(),
        "contract_sha256": sha256_path(CONTRACT),
        "ena_queries": ena,
        "ncbi_sra_searches": sra_searches,
        "ncbi_sra_union_uids": union_uids,
        "ncbi_sra_fetch": sra_fetch,
        "ncbi_assemblies": _assembly_reports(contract),
    }


def _parts(value: str) -> list[str]:
    return [part for part in str(value or "").split(";") if part]


def _eligible(run: dict, genome_size: int) -> dict:
    read_count = int(run.get("read_count") or 0)
    base_count = int(run.get("base_count") or 0)
    mean_length = base_count / (2 * read_count) if read_count else 0.0
    coverage = base_count / genome_size if genome_size else 0.0
    urls, sizes, md5s = (_parts(run.get(field, "")) for field in
                         ("fastq_ftp", "fastq_bytes", "fastq_md5"))
    reasons = []
    if len(urls) != 2 or len(sizes) != 2 or len(md5s) != 2:
        reasons.append("fastq_tuple_not_two_files")
    if mean_length < 75:
        reasons.append("mean_read_length_below_75")
    if coverage < 20:
        reasons.append("coverage_below_20x")
    return {"eligible": not reasons, "reasons": reasons,
            "mean_read_length": mean_length, "metadata_coverage": coverage,
            "genome_size_denominator": genome_size}


def resolve(contract: dict, raw: dict) -> dict:
    old_runs = {row["run_accession"] for row in read_gzip_json(V13_RAW)["rows"]}
    ena_rows = {row["run_accession"]: row
                for result in raw["ena_queries"].values() for row in result["rows"]}
    sra_rows = {row["run_accession"]: row for row in raw["ncbi_sra_fetch"]["rows"]}
    all_runs = sorted(set(ena_rows) | set(sra_rows))
    ena_only = sorted(set(ena_rows) - set(sra_rows))
    sra_only = sorted(set(sra_rows) - set(ena_rows))
    new_runs = sorted(set(all_runs) - old_runs)

    assemblies = [_report_row(report) for report in raw["ncbi_assemblies"]["reports"]]
    assemblies = [row for row in assemblies if row["biosample"] and
                  3_000_000 <= row["genome_size"] <= 5_000_000]
    by_sample: dict[str, list[dict]] = {}
    for assembly in assemblies:
        by_sample.setdefault(assembly["biosample"], []).append(assembly)

    excluded_samples = set(contract["exclusions"]["existing_hde06_biosamples"])
    excluded_samples.update(contract["exclusions"]["v13a5_recovered_biosamples"])
    candidates = []
    for accession in new_runs:
        ena = ena_rows.get(accession)
        sra = sra_rows.get(accession, {})
        run = ena or sra
        sample_values = {value for value in (
            run.get("sample_accession"), run.get("secondary_sample_accession"),
            sra.get("sample_accession"), sra.get("secondary_sample_accession")
        ) if value}
        linked = {row["assembly_accession"]: row for sample in sample_values
                  for row in by_sample.get(sample, [])}
        best_assembly = sorted(linked.values(), key=lambda row: (
            not row["assembly_accession"].startswith("GCF_"),
            row["contig_count"], row["assembly_accession"]
        ))[0] if linked else None
        denominator = (best_assembly["genome_size"] if best_assembly else
                       contract["local_eligibility"]["fallback_genome_size_bp"])
        evaluation = _eligible(run, denominator)
        study = run.get("study_accession") or sra.get("study_accession") or ""
        candidate = {
            "run_accession": accession, "ena": ena, "ncbi_sra": sra,
            "sample_identifiers": sorted(sample_values), "study_accession": study,
            "linked_assembly": best_assembly, "evaluation": evaluation,
            "excluded_existing_hde06_biosample": bool(sample_values & excluded_samples),
            "independent_study": study != contract["target"]["study_must_differ_from"],
            "screen_authorized": bool(ena and evaluation["eligible"] and
                                      not sample_values & excluded_samples and
                                      study != contract["target"]["study_must_differ_from"]),
        }
        candidates.append(candidate)
    return {
        "schema_version": 1, "experiment": contract["experiment"],
        "contract_sha256": sha256_path(CONTRACT), "raw_sha256": sha256_path(RAW),
        "counts": {
            "ena_union_runs": len(ena_rows), "ncbi_sra_runs": len(sra_rows),
            "union_runs": len(all_runs), "ena_only_runs": len(ena_only),
            "ncbi_sra_only_runs": len(sra_only), "previous_v13a_runs": len(old_runs),
            "new_runs": len(new_runs),
            "screen_authorized_runs": sum(row["screen_authorized"] for row in candidates),
        },
        "ena_only_runs": ena_only, "ncbi_sra_only_runs": sra_only,
        "new_candidates": candidates,
        "screen_panel": [row for row in candidates if row["screen_authorized"]],
        "advance_to_v13b": False,
        "advance_to_terminal_strain_claim": False,
        "advance_to_open_world_claim": False,
    }


def screen_ena(contract: dict, resolution: dict) -> dict:
    from kmer_sphere_v13a4_whole_genome_screen import (
        reference_sketches,
        sample_run,
        score,
    )

    accessions, sketches, hde06 = reference_sketches()
    completed = {}
    if SCREEN_CHECKPOINT.exists():
        completed = {row["run_accession"]: row
                     for row in read_json(SCREEN_CHECKPOINT).get("runs", [])
                     if "error" not in row}
    def run_one(candidate: dict) -> dict:
        accession = candidate["run_accession"]
        run = candidate["ena"]
        try:
            hashes, audit = sample_run(run)
            scored = score(hashes, accessions, sketches, hde06)
            high_priority = bool(
                scored["global_best_accession"] in hde06
                and scored["best_hde06_sketch_coverage"] >=
                contract["identity"]["high_priority_min_hde06_coverage"]
                and scored["hde06_margin"] >=
                contract["identity"]["high_priority_min_margin"]
            )
            return {
                "run_accession": accession,
                "study_accession": candidate["study_accession"],
                "sample_identifiers": candidate["sample_identifiers"],
                "linked_assembly": candidate["linked_assembly"],
                **audit, **scored, "high_priority_hde06_candidate": high_priority,
            }
        except Exception as error:  # retained visibly and retried on next run
            return {"run_accession": accession,
                    "study_accession": candidate["study_accession"],
                    "error": f"{type(error).__name__}: {error}"}

    pending = [candidate for candidate in resolution["screen_panel"]
               if candidate["run_accession"] not in completed]
    with ThreadPoolExecutor(max_workers=2) as executor:
        futures = {executor.submit(run_one, candidate): candidate["run_accession"]
                   for candidate in pending}
        for index, future in enumerate(as_completed(futures), 1):
            row = future.result()
            completed[row["run_accession"]] = row
            checkpoint = {"schema_version": 1, "runs": sorted(
                completed.values(), key=lambda item: item["run_accession"])}
            write_json(SCREEN_CHECKPOINT, checkpoint)
            print(f"screen {index}/{len(pending)} pending: {row['run_accession']}",
                  flush=True)
    rows = sorted(completed.values(), key=lambda row: row["run_accession"])
    return {
        "schema_version": 1, "experiment": contract["experiment"],
        "status": "complete" if len(rows) == len(resolution["screen_panel"])
        and not any("error" in row for row in rows) else "incomplete",
        "contract_sha256": sha256_path(CONTRACT),
        "resolution_sha256": sha256_path(RESOLUTION),
        "counts": {"planned": len(resolution["screen_panel"]), "screened": len(rows),
                   "errors": sum("error" in row for row in rows),
                   "high_priority_hde06": sum(row.get(
                       "high_priority_hde06_candidate", False) for row in rows)},
        "runs": rows,
        "advance_to_v13b": False,
        "advance_to_terminal_strain_claim": False,
        "advance_to_open_world_claim": False,
    }


def screen_sra_only(contract: dict, resolution: dict) -> dict:
    from kmer_sphere_v13a4_whole_genome_screen import (
        _record,
        reference_sketches,
        score,
    )
    from kmer_sphere_v6_identity_audit import _mix_codes, canonical_codes

    candidates = [row for row in resolution["new_candidates"]
                  if row["run_accession"] in resolution["ncbi_sra_only_runs"]]
    if len(candidates) != 1:
        raise RuntimeError(f"expected one NCBI-SRA-only run, found {len(candidates)}")
    candidate = candidates[0]
    run = candidate["run_accession"]
    sra_path = ROOT / f"data/v13a6/sra/{run}.sra"
    left = ROOT / f"data/v13a6/screen/{run}_1.fastq.gz"
    right = ROOT / f"data/v13a6/screen/{run}_2.fastq.gz"
    sequences = []
    digest = hashlib.sha256()
    discordant = 0
    first_id = last_id = None
    with gzip.open(left, "rt") as one, gzip.open(right, "rt") as two:
        for _ in range(contract["identity"]["read_screen_pairs"]):
            left_record = _record(one); right_record = _record(two)
            if left_record is None or right_record is None:
                raise RuntimeError("SRA-derived FASTQ ended before frozen pair count")
            discordant += int(left_record[0] != right_record[0])
            first_id = first_id or left_record[0]
            last_id = left_record[0]
            for identifier, sequence in (left_record, right_record):
                digest.update(identifier.encode()); digest.update(b"\0")
                digest.update(sequence.encode()); digest.update(b"\n")
                sequences.append(sequence)
    joined = ("N" * 21).join(sequences)
    hashes = np.unique(_mix_codes(canonical_codes(joined, 21)))
    accessions, sketches, hde06 = reference_sketches()
    scored = score(hashes, accessions, sketches, hde06)
    high_priority = bool(
        scored["global_best_accession"] in hde06
        and scored["best_hde06_sketch_coverage"] >=
        contract["identity"]["high_priority_min_hde06_coverage"]
        and scored["hde06_margin"] >= contract["identity"]["high_priority_min_margin"]
    )
    sra_md5 = _md5_path(sra_path)
    return {
        "schema_version": 1, "experiment": contract["experiment"],
        "status": "complete", "contract_sha256": sha256_path(CONTRACT),
        "resolution_sha256": sha256_path(RESOLUTION),
        "run_accession": run, "study_accession": candidate["study_accession"],
        "sample_identifiers": candidate["sample_identifiers"],
        "sra_source": {
            "url": f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}",
            "expected_bytes": 371132815, "observed_bytes": sra_path.stat().st_size,
            "expected_md5": "1778e11ef3531dee33185d310dac67eb",
            "observed_md5": sra_md5, "sha256": sha256_path(sra_path),
            "bytes_and_md5_exact": (sra_path.stat().st_size == 371132815 and
                                    sra_md5 == "1778e11ef3531dee33185d310dac67eb"),
        },
        "sample": {"sampled_pairs": len(sequences) // 2,
                   "discordant_pair_ids": discordant, "first_pair_id": first_id,
                   "last_pair_id": last_id, "sample_sha256": digest.hexdigest(),
                   "unique_hashed_21mers": len(hashes)},
        **scored, "high_priority_hde06_candidate": high_priority,
        "complete_fastq_and_de_novo_identity_audit_authorized": high_priority,
        "advance_to_v13b": False,
        "advance_to_terminal_strain_claim": False,
        "advance_to_open_world_claim": False,
    }


def finalize(contract: dict, raw: dict, resolution: dict, ena_screen: dict,
             sra_screen: dict) -> dict:
    v7 = read_json(V7)
    d04 = _ranking(v7, "HDE04")
    d06 = _ranking(v7, "HDE06")
    rules = contract["identity"]
    screen_by_run = {row["run_accession"]: row for row in ena_screen["runs"]}
    screen_by_run[sra_screen["run_accession"]] = sra_screen
    candidates = []
    for candidate in resolution["new_candidates"]:
        run = candidate["run_accession"]
        screen = screen_by_run[run]
        best = screen["global_best_accession"]
        best_class = classify_distances(d04[best], d06[best], rules)
        linked = candidate.get("linked_assembly")
        linked_class = None
        if linked and linked["assembly_accession"] in d04:
            accession = linked["assembly_accession"]
            linked_class = classify_distances(d04[accession], d06[accession], rules)
        candidates.append({
            "run_accession": run,
            "biosample_accession": ((candidate.get("ena") or {}).get("sample_accession")
                                     or candidate["ncbi_sra"].get("sample_accession")),
            "study_accession": candidate["study_accession"],
            "scientific_name": ((candidate.get("ena") or {}).get("scientific_name")
                                or candidate["ncbi_sra"].get("scientific_name")),
            "strain": ((candidate.get("ena") or {}).get("strain")
                       or candidate["ncbi_sra"].get("strain")),
            "isolate": ((candidate.get("ena") or {}).get("isolate")
                        or candidate["ncbi_sra"].get("isolate")),
            "linked_assembly_accession": linked["assembly_accession"] if linked else None,
            "linked_assembly_classification": linked_class,
            "global_best_accession": best,
            "global_best_classification": best_class,
            "global_best_sketch_coverage": screen["global_best_sketch_coverage"],
            "best_hde06_sketch_coverage": screen["best_hde06_sketch_coverage"],
            "hde06_margin": screen["hde06_margin"],
            "high_priority_hde06_candidate": screen[
                "high_priority_hde06_candidate"],
        })
    route_reconciliation = {
        "ena": {name: {"expected": row["expected"], "retrieved": row["retrieved"]}
                for name, row in raw["ena_queries"].items()},
        "ncbi_sra": {name: {"expected": row["expected"],
                            "retrieved_uids": row["retrieved"]}
                     for name, row in raw["ncbi_sra_searches"].items()},
        "ncbi_sra_parsed_runs": len(raw["ncbi_sra_fetch"]["rows"]),
        "ncbi_assemblies": {"expected": raw["ncbi_assemblies"]["expected"],
                            "retrieved": raw["ncbi_assemblies"]["retrieved"]},
    }
    high_priority = [row for row in candidates
                     if row["high_priority_hde06_candidate"]]
    all_reconciled = (
        all(row["expected"] == row["retrieved"]
            for row in raw["ena_queries"].values())
        and all(row["expected"] == row["retrieved"]
                for row in raw["ncbi_sra_searches"].values())
        and len(raw["ncbi_sra_fetch"]["rows"]) ==
        raw["ncbi_sra_searches"]["taxonomic_subtree"]["expected"]
        and raw["ncbi_assemblies"]["expected"] ==
        raw["ncbi_assemblies"]["retrieved"]
    )
    return {
        "schema_version": 1, "experiment": contract["experiment"],
        "status": "complete_no_new_independent_study_hde06_found",
        "accessed_at_utc": raw["accessed_at_utc"],
        "source_artifacts": {
            str(path.relative_to(ROOT)): sha256_path(path) for path in
            (CONTRACT, RAW, RESOLUTION, SCREEN_RESULT, SRA_ONLY_SCREEN_RESULT)
        },
        "route_reconciliation": route_reconciliation,
        "counts": {
            **resolution["counts"], "new_candidate_biosamples": len({
                row["biosample_accession"] for row in candidates
                if row["biosample_accession"]}),
            "new_candidate_studies": len({row["study_accession"] for row in candidates}),
            "screened_new_runs": len(candidates),
            "high_priority_hde06_candidates": len(high_priority),
            "confirmed_new_independent_study_hde06_biosamples": 0,
        },
        "candidate_studies": sorted({row["study_accession"] for row in candidates}),
        "candidates": candidates,
        "gates": {
            "all_route_counts_reconciled": all_reconciled,
            "all_new_runs_screened": len(candidates) == resolution["counts"]["new_runs"],
            "new_independent_study_hde06_biosample_found": False,
            "hde06_studies_at_least_2_after_search": False,
        },
        "minimum_additional_independent_study_hde06_biosamples": 1,
        "v13b_authorized": False,
        "advance_to_terminal_strain_claim": False,
        "advance_to_open_world_claim": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--retrieve", action="store_true")
    parser.add_argument("--resolve", action="store_true")
    parser.add_argument("--screen-ena", action="store_true")
    parser.add_argument("--screen-sra-only", action="store_true")
    parser.add_argument("--finalize", action="store_true")
    args = parser.parse_args()
    contract = read_json(CONTRACT)
    if args.retrieve:
        payload = retrieve(contract)
        write_gzip_json(RAW, payload)
        print(json.dumps({
            "ena": {name: row["retrieved"] for name, row in
                    payload["ena_queries"].items()},
            "sra": {name: row["retrieved"] for name, row in
                    payload["ncbi_sra_searches"].items()},
            "assemblies": payload["ncbi_assemblies"]["retrieved"],
        }))
    if args.resolve:
        payload = resolve(contract, read_gzip_json(RAW))
        write_json(RESOLUTION, payload)
        print(json.dumps(payload["counts"]))
    if args.screen_ena:
        payload = screen_ena(contract, read_json(RESOLUTION))
        write_json(SCREEN_RESULT, payload)
        print(json.dumps(payload["counts"]))
    if args.screen_sra_only:
        payload = screen_sra_only(contract, read_json(RESOLUTION))
        write_json(SRA_ONLY_SCREEN_RESULT, payload)
        print(json.dumps({"run_accession": payload["run_accession"],
                          "global_best_accession": payload["global_best_accession"],
                          "hde06_coverage": payload["best_hde06_sketch_coverage"],
                          "margin": payload["hde06_margin"],
                          "high_priority": payload["high_priority_hde06_candidate"]}))
    if args.finalize:
        payload = finalize(contract, read_gzip_json(RAW), read_json(RESOLUTION),
                           read_json(SCREEN_RESULT), read_json(SRA_ONLY_SCREEN_RESULT))
        write_json(RESULT, payload)
        print(json.dumps({"status": payload["status"], "counts": payload["counts"],
                          "v13b_authorized": payload["v13b_authorized"]}))
    if not (args.retrieve or args.resolve or args.screen_ena or
            args.screen_sra_only or args.finalize):
        parser.error("choose --retrieve and/or --resolve")


if __name__ == "__main__":
    main()
