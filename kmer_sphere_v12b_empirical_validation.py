"""V12b empirical FASTQ validation for the frozen neighborhood caller."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import re
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from contextlib import ExitStack
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from kmer_sphere_v6_identity_audit import (
    MARKER_K,
    _write_json,
    canonical_codes_with_positions,
    file_sha256,
)
from kmer_sphere_v7_neighborhood_audit import TARGETS
from kmer_sphere_v8_read_validation import _marker_index
from kmer_sphere_v8b_aggregation import candidate_calls, evidence_metrics
from kmer_sphere_v11_validation import ExactPatternOracle


SEED = 20260809
PREREGISTRATION = "docs/kmer-sphere-v12b-preregistration.md"
V7_PANEL = Path("results/kmer_sphere_v7_neighborhood_panel.json")
V8_PANEL = Path("results/kmer_sphere_v8_read_panel.json")
V8B_SELECTION = Path("results/kmer_sphere_v8b_selection.json")
V12A_RESULT = Path("results/kmer_sphere_v12a_metadata_audit.json")
V12A3_PANEL = Path("results/kmer_sphere_v12a3_panel.json")
V12A3_RESULT = Path("results/kmer_sphere_v12a3_identity.json")
PANEL_PATH = Path("results/kmer_sphere_v12b_panel.json")
RAW_ENA_PATH = Path("results/kmer_sphere_v12b_ena_raw.json.gz")
MATERIALIZATION_PATH = Path("results/kmer_sphere_v12b_materialization.json")
RESULT_PATH = Path("results/kmer_sphere_v12b_validation.json")
FIGURE_PATH = Path("results/kmer_sphere_v12b_validation.png")
FIGURE_PDF_PATH = Path("results/kmer_sphere_v12b_validation.pdf")
DATA_DIR = Path("data/v12b")
SOURCE_DIR = DATA_DIR / "source_reads"
LIBRARY_DIR = DATA_DIR / "libraries"

ENA_SEARCH_ENDPOINT = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_COUNT_ENDPOINT = "https://www.ebi.ac.uk/ena/portal/api/count"
ENA_FIELDS = (
    "run_accession,experiment_accession,sample_accession,"
    "secondary_sample_accession,study_accession,scientific_name,"
    "instrument_platform,instrument_model,library_strategy,library_source,"
    "library_layout,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5,"
    "first_public"
)

# Biological choices are inherited from V12a/V12a3, not selected from V12b data.
RUN_SPECS = (
    {
        "run_accession": "SRR22121255", "target_assembly": "GCF_026095215.1",
        "assembly_biosample": "SAMN31497795", "run_biosample": "SAMN31497795",
        "strain": "F3-7", "role": "positive", "expected_label": "HDE04",
        "provenance": "exact_biosample_low_margin", "genome_size": 4_135_515,
        "source_directory": str(SOURCE_DIR),
    },
    {
        "run_accession": "SRR31382218", "target_assembly": "GCF_050314935.1",
        "assembly_biosample": "SAMN44795552", "run_biosample": "SAMN44795552",
        "strain": "SGI.055", "role": "positive", "expected_label": "HDE04",
        "provenance": "exact_biosample_high_margin", "genome_size": 3_375_311,
        "source_directory": str(SOURCE_DIR),
    },
    {
        "run_accession": "SRR9729124", "target_assembly": "GCF_016803185.1",
        "assembly_biosample": "SAMN12329126", "run_biosample": "SAMN12328921",
        "strain": "Y7FG", "role": "positive", "expected_label": "HDE06",
        "provenance": "strain_alias_identity_audited", "genome_size": 4_127_533,
        "source_directory": "data/v12a3/reads",
    },
    {
        "run_accession": "SRR9729120", "target_assembly": "GCF_016803255.1",
        "assembly_biosample": "SAMN12329125", "run_biosample": "SAMN12328920",
        "strain": "Y7XP", "role": "positive", "expected_label": "HDE06",
        "provenance": "strain_alias_identity_audited", "genome_size": 4_122_125,
        "source_directory": "data/v12a3/reads",
    },
    {
        "run_accession": "SRR15171190", "target_assembly": "GCF_025151535.1",
        "assembly_biosample": "SAMN20222705", "run_biosample": "SAMN20222705",
        "strain": "DSM 18205", "role": "background", "expected_label": None,
        "provenance": "exact_biosample_background", "genome_size": 3_325_514,
        "source_directory": str(SOURCE_DIR),
    },
    {
        "run_accession": "SRR22121293", "target_assembly": "GCF_026015505.1",
        "assembly_biosample": "SAMN31497810", "run_biosample": "SAMN31497810",
        "strain": "Ind63-37", "role": "outside_both", "expected_label": None,
        "provenance": "exact_biosample_outside_both_identity_audited",
        "genome_size": 3_889_538, "source_directory": "data/v12a3/reads",
    },
)


def stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _json_bytes(payload: object) -> bytes:
    return (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode()


def write_reproducible_gzip(path: Path, payload: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            handle.write(payload)


def _ena_urls() -> tuple[str, str, str]:
    query = " OR ".join(
        f'run_accession="{row["run_accession"]}"' for row in RUN_SPECS
    )
    count_url = ENA_COUNT_ENDPOINT + "?" + urllib.parse.urlencode({
        "result": "read_run", "query": query,
    })
    search_url = ENA_SEARCH_ENDPOINT + "?" + urllib.parse.urlencode({
        "result": "read_run", "query": query, "format": "json",
        "fields": ENA_FIELDS, "limit": "0",
    })
    return query, count_url, search_url


def retrieve_ena_snapshot() -> tuple[list[dict], dict]:
    query, count_url, search_url = _ena_urls()
    request_headers = {"User-Agent": "helixatlas-v12b/1.0"}
    with urllib.request.urlopen(
        urllib.request.Request(count_url, headers=request_headers), timeout=90
    ) as response:
        count_text = response.read().decode()
    with urllib.request.urlopen(
        urllib.request.Request(search_url, headers=request_headers), timeout=90
    ) as response:
        search_text = response.read().decode()
    count_lines = [line.strip() for line in count_text.splitlines() if line.strip()]
    if count_lines != ["count", str(len(RUN_SPECS))]:
        raise RuntimeError(f"ENA exact-run count did not reconcile: {count_lines}")
    rows = json.loads(search_text)
    raw = {
        "schema_version": 1,
        "accessed_at_utc": datetime.now(timezone.utc).isoformat(),
        "source": "ENA Portal API",
        "query": query,
        "count_url": count_url,
        "search_url": search_url,
        "count_response": count_text,
        "search_response": search_text,
        "count_response_sha256": hashlib.sha256(count_text.encode()).hexdigest(),
        "search_response_sha256": hashlib.sha256(search_text.encode()).hexdigest(),
    }
    return rows, raw


def _validate_ena_rows(rows: list[dict]) -> list[dict]:
    expected = {row["run_accession"]: row for row in RUN_SPECS}
    if len(rows) != len(expected):
        raise ValueError("ENA row count differs from frozen exact-run count")
    if {row.get("run_accession") for row in rows} != set(expected):
        raise ValueError("ENA run accessions differ from the frozen panel")
    normalized = []
    for raw in rows:
        run = raw["run_accession"]
        spec = expected[run]
        required = {
            "sample_accession": spec["run_biosample"],
            "instrument_platform": "ILLUMINA", "library_strategy": "WGS",
            "library_source": "GENOMIC", "library_layout": "PAIRED",
        }
        for field, value in required.items():
            if raw.get(field) != value:
                raise ValueError(f"{run}: unexpected {field}={raw.get(field)!r}")
        read_count, base_count = int(raw["read_count"]), int(raw["base_count"])
        names = raw["fastq_ftp"].split(";")
        sizes = [int(value) for value in raw["fastq_bytes"].split(";")]
        md5s = raw["fastq_md5"].split(";")
        if not (read_count > 0 and base_count > 0 and len(names) == len(sizes)
                == len(md5s) == 2):
            raise ValueError(f"{run}: incomplete paired FASTQ metadata")
        files = []
        for mate, (ftp_path, size, md5) in enumerate(zip(names, sizes, md5s), 1):
            expected_name = f"{run}_{mate}.fastq.gz"
            if (not ftp_path.startswith("ftp.sra.ebi.ac.uk/vol1/fastq/")
                    or Path(ftp_path).name != expected_name
                    or not re.fullmatch(r"[0-9a-f]{32}", md5)
                    or size <= 0):
                raise ValueError(f"{run}: invalid ENA FASTQ field")
            files.append({
                "mate": mate, "name": expected_name,
                "url": "https://" + ftp_path, "bytes": size, "md5": md5,
                "local_path": str(Path(spec["source_directory"]) / expected_name),
            })
        normalized.append({
            **spec,
            "experiment_accession": raw["experiment_accession"],
            "secondary_sample_accession": raw["secondary_sample_accession"],
            "study_accession": raw["study_accession"],
            "scientific_name": raw["scientific_name"],
            "instrument_model": raw["instrument_model"],
            "first_public": raw["first_public"],
            "source_pair_count": read_count, "source_base_count": base_count,
            "mean_pair_bases": base_count / read_count, "files": files,
        })
    return sorted(normalized, key=lambda row: row["run_accession"])


def selected_indices(total: int, count: int, seed: int) -> np.ndarray:
    if count < 0 or count > total:
        raise ValueError("sample count is outside the source-pair range")
    values = np.random.default_rng(seed).choice(total, size=count, replace=False)
    return np.sort(values.astype("<u8", copy=False))


def indices_sha256(values: np.ndarray) -> str:
    return hashlib.sha256(np.asarray(values, dtype="<u8").tobytes()).hexdigest()


def _component(source: dict, coverage: float, library_id: str) -> dict:
    count = round(coverage * source["genome_size"] / source["mean_pair_bases"])
    seed = stable_seed(f"sample:{library_id}:{source['run_accession']}")
    indexes = selected_indices(source["source_pair_count"], count, seed)
    return {
        "run_accession": source["run_accession"],
        "target_assembly": source["target_assembly"],
        "role": source["role"], "requested_coverage": coverage,
        "expected_pair_count": count, "sampling_seed": seed,
        "selected_indices_sha256": indices_sha256(indexes),
    }


def _library_design(sources: list[dict]) -> list[dict]:
    by_run = {row["run_accession"]: row for row in sources}
    positives = [row for row in RUN_SPECS if row["role"] == "positive"]
    background = by_run["SRR15171190"]
    blocks: list[dict] = []
    for coverage in (1.0, 0.5, 0.25):
        token = f"c{round(coverage * 100):03d}"
        for replicate in (1, 2, 3):
            block_id = f"{token}_r{replicate}"
            rows = []
            for spec in positives:
                source = by_run[spec["run_accession"]]
                strain_token = re.sub(r"[^A-Za-z0-9]+", "-", spec["strain"]).strip("-")
                library_id = f"pos_{spec['expected_label']}_{strain_token}_{block_id}"
                rows.append({
                    "library_id": library_id, "category": "positive",
                    "biological_unit": spec["run_accession"],
                    "strain": spec["strain"], "target_label": spec["expected_label"],
                    "expected_labels": [spec["expected_label"]],
                    "target_coverage": coverage, "technical_replicate": replicate,
                    "block_id": block_id,
                    "components": [
                        _component(source, coverage, library_id),
                        _component(background, 10.0 - coverage, library_id),
                    ],
                })
            rows.sort(key=lambda row: (stable_seed(f"within:{block_id}:{row['library_id']}"),
                                       row["library_id"]))
            blocks.append({"block_id": block_id, "rows": rows})
    blocks.sort(key=lambda block: (stable_seed(f"block:{block['block_id']}"),
                                   block["block_id"]))
    controls = []
    for source, name in ((background, "background_DSM18205_c1000"),
                         (by_run["SRR22121293"], "outside_Ind63-37_c1000")):
        controls.append({
            "library_id": name, "category": source["role"],
            "biological_unit": source["run_accession"], "strain": source["strain"],
            "target_label": None, "expected_labels": [], "target_coverage": None,
            "technical_replicate": None, "block_id": "negative_control",
            "components": [_component(source, 10.0, name)],
        })
    controls.sort(key=lambda row: (stable_seed(f"control:{row['library_id']}"),
                                   row["library_id"]))
    boundary_rng = np.random.default_rng(stable_seed("control-boundaries"))
    boundaries = sorted(int(value) for value in boundary_rng.choice(
        np.arange(1, len(blocks)), size=2, replace=False
    ))
    libraries = []
    control_by_boundary = dict(zip(boundaries, controls))
    for block_index, block in enumerate(blocks):
        if block_index in control_by_boundary:
            libraries.append(control_by_boundary[block_index])
        libraries.extend(block["rows"])
    for run_order, row in enumerate(libraries):
        row["run_order"] = run_order
        row["expected_pair_count"] = sum(
            component["expected_pair_count"] for component in row["components"]
        )
    if len(libraries) != 38:
        raise AssertionError("V12b design must contain exactly 38 libraries")
    return libraries


def build_panel(rows: list[dict], raw_snapshot_sha256: str = "test") -> dict:
    sources = _validate_ena_rows(rows)
    selection = json.loads(V8B_SELECTION.read_text())
    caller = selection["selected_candidate"]
    if caller.get("candidate_id") != "sparse_o8_t8_c050":
        raise RuntimeError("V12b requires the locked V8b caller")
    v12a3 = json.loads(V12A3_RESULT.read_text())
    if not v12a3.get("advance_to_caller_validation"):
        raise RuntimeError("V12a3 did not authorize caller validation")
    audited_runs = {row["run_accession"] for row in v12a3["runs"] if row["all_pass"]}
    if not {"SRR9729124", "SRR9729120", "SRR22121293"} <= audited_runs:
        raise RuntimeError("V12a3 identity-audited source set is incomplete")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v12b_empirical_caller_validation",
        "status": "frozen_before_new_fastq_download_or_caller_outcomes",
        "seed": SEED, "preregistration": PREREGISTRATION,
        "frozen_at_utc": datetime.now(timezone.utc).isoformat(),
        "source_artifacts": {
            "v7_panel_sha256": file_sha256(V7_PANEL),
            "v8_panel_sha256": file_sha256(V8_PANEL),
            "v8b_selection_sha256": file_sha256(V8B_SELECTION),
            "v12a_result_sha256": file_sha256(V12A_RESULT),
            "v12a3_panel_sha256": file_sha256(V12A3_PANEL),
            "v12a3_result_sha256": file_sha256(V12A3_RESULT),
            "ena_raw_snapshot_sha256": raw_snapshot_sha256,
        },
        "caller": caller,
        "oracle": "V11 Aho-Corasick exact DNA string matcher",
        "coverage_definition": "raw paired sequence bases / linked assembly length",
        "sources": sources, "libraries": _library_design(sources),
        "advance_gates": {
            "source_integrity_all": True, "materialization_reconciliation_all": True,
            "numeric_oracle_exact_all": True,
            "one_x_sensitivity_per_unit": "3/3",
            "half_x_sensitivity_per_unit": ">=2/3",
            "absent_label_calls": 0, "quarter_x_is_gating": False,
        },
        "claim_boundary": {
            "closed_panel_only": True, "terminal_strain_claim": False,
            "open_world_claim": False,
        },
    }
    return payload


def freeze_panel(path: Path = PANEL_PATH) -> dict:
    if path.exists():
        return json.loads(path.read_text())
    rows, raw = retrieve_ena_snapshot()
    write_reproducible_gzip(RAW_ENA_PATH, _json_bytes(raw))
    panel = build_panel(rows, file_sha256(RAW_ENA_PATH))
    _write_json(path, panel)
    return panel


def scan_pairs_variable(
    pairs: list[tuple[str, str]], marker_codes: np.ndarray,
    marker_anchor: np.ndarray, marker_island: np.ndarray, anchor_count: int,
) -> np.ndarray:
    """Numeric production scan without the historical fixed-150-bp assumption."""
    if not pairs:
        return np.zeros(anchor_count, dtype=np.int64)
    delimiter = "N" * MARKER_K
    parts, ends, length = [], [], 0
    for r1, r2 in pairs:
        part = r1 + delimiter + r2 + delimiter
        parts.append(part); length += len(part); ends.append(length)
    sequence = "".join(parts)
    codes, positions = canonical_codes_with_positions(sequence, MARKER_K)
    indexes = np.searchsorted(marker_codes, codes)
    valid = indexes < len(marker_codes)
    matched = valid.copy()
    matched[valid] = marker_codes[indexes[valid]] == codes[valid]
    if not matched.any():
        return np.zeros(anchor_count, dtype=np.int64)
    marker_indexes = indexes[matched]
    pair_indexes = np.searchsorted(np.asarray(ends), positions[matched], side="right")
    groups = pair_indexes * anchor_count + marker_anchor[marker_indexes]
    island_base = int(marker_island.max()) + 1
    distinct = np.unique(groups * island_base + marker_island[marker_indexes])
    supported_groups, island_counts = np.unique(
        distinct // island_base, return_counts=True
    )
    supported = supported_groups[island_counts >= 2] % anchor_count
    return np.bincount(supported, minlength=anchor_count).astype(np.int64)


def failure_reasons(metrics: dict, caller: dict) -> list[str]:
    reasons = []
    if metrics["anchors_with_any_phased_fragment"] < caller["minimum_occupied_anchors"]:
        reasons.append("occupied_anchors_below_8")
    if metrics["total_phased_fragments"] < caller["minimum_total_phased_fragments"]:
        reasons.append("phased_fragments_below_8")
    concentration = metrics["maximum_single_anchor_fraction"]
    if concentration is None:
        reasons.append("concentration_missing")
    elif concentration > caller["maximum_single_anchor_fraction"]:
        reasons.append("single_anchor_concentration_above_0.50")
    return reasons


def file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def verify_source_files(panel: dict) -> list[dict]:
    audits = []
    for source in panel["sources"]:
        files = []
        for expected in source["files"]:
            path = Path(expected["local_path"])
            if not path.exists():
                raise FileNotFoundError(
                    f"missing {path}; run scripts/download_v12b_empirical_panel.sh"
                )
            observed_bytes = path.stat().st_size
            observed_md5 = file_md5(path)
            files.append({
                "path": str(path), "expected_bytes": expected["bytes"],
                "observed_bytes": observed_bytes, "expected_md5": expected["md5"],
                "observed_md5": observed_md5,
                "all_pass": (observed_bytes == expected["bytes"]
                             and observed_md5 == expected["md5"]),
            })
        audits.append({
            "run_accession": source["run_accession"], "files": files,
            "all_pass": all(row["all_pass"] for row in files),
        })
    if not all(row["all_pass"] for row in audits):
        raise RuntimeError("one or more source FASTQ integrity checks failed")
    return audits


def _pair_name(header: str) -> str:
    if not header.startswith("@"):
        raise ValueError("FASTQ header does not start with @")
    return header[1:].split()[0].removesuffix("/1").removesuffix("/2")


def _read_fastq_record(handle) -> tuple[str, str, str, str] | None:
    header = handle.readline().rstrip("\n\r")
    if not header:
        return None
    sequence = handle.readline().rstrip("\n\r").upper()
    plus = handle.readline().rstrip("\n\r")
    quality = handle.readline().rstrip("\n\r")
    if not sequence or not plus.startswith("+") or len(sequence) != len(quality):
        raise ValueError("truncated or malformed FASTQ record")
    if set(sequence) - set("ACGTN"):
        raise ValueError("FASTQ sequence contains a non-IUPAC-ACGTN symbol")
    return header, sequence, plus, quality


def _open_reproducible_fastq(stack: ExitStack, path: Path):
    raw = stack.enter_context(path.open("wb"))
    compressed = stack.enter_context(
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6)
    )
    return stack.enter_context(io.TextIOWrapper(compressed, encoding="ascii", newline="\n"))


def _component_indexes(source: dict, component: dict) -> np.ndarray:
    indexes = selected_indices(
        source["source_pair_count"], component["expected_pair_count"],
        component["sampling_seed"],
    )
    if indices_sha256(indexes) != component["selected_indices_sha256"]:
        raise RuntimeError("regenerated selected-index digest differs from frozen panel")
    return indexes


def materialize_libraries(
    panel: dict, path: Path = MATERIALIZATION_PATH,
    library_dir: Path = LIBRARY_DIR,
) -> dict:
    if path.exists():
        return json.loads(path.read_text())
    source_file_audits = verify_source_files(panel)
    library_dir.mkdir(parents=True, exist_ok=True)
    libraries = {row["library_id"]: row for row in panel["libraries"]}
    source_by_run = {row["run_accession"]: row for row in panel["sources"]}
    written = {
        library_id: {
            "component_pairs": Counter(), "component_bases": Counter(),
        }
        for library_id in libraries
    }
    source_stream_audits = []

    with ExitStack() as stack:
        outputs = {}
        for library_id in libraries:
            outputs[library_id] = (
                _open_reproducible_fastq(stack, library_dir / f"{library_id}_R1.fastq.gz"),
                _open_reproducible_fastq(stack, library_dir / f"{library_id}_R2.fastq.gz"),
            )

        for source_number, source in enumerate(panel["sources"], start=1):
            run = source["run_accession"]
            selections = []
            for library in panel["libraries"]:
                for component in library["components"]:
                    if component["run_accession"] == run:
                        selections.append((library["library_id"], component,
                                           _component_indexes(source, component)))
            event_indexes = np.concatenate([row[2] for row in selections])
            event_library = np.concatenate([
                np.full(len(row[2]), index, dtype=np.int16)
                for index, row in enumerate(selections)
            ])
            order = np.argsort(event_indexes, kind="stable")
            event_indexes, event_library = event_indexes[order], event_library[order]
            cursor = 0
            pair_count = base_count = discordant = 0
            r1_path, r2_path = (Path(row["local_path"]) for row in source["files"])
            with gzip.open(r1_path, "rt") as left, gzip.open(r2_path, "rt") as right:
                while True:
                    first, second = _read_fastq_record(left), _read_fastq_record(right)
                    if first is None and second is None:
                        break
                    if first is None or second is None:
                        raise ValueError(f"{run}: mate files have different record counts")
                    if _pair_name(first[0]) != _pair_name(second[0]):
                        discordant += 1
                    pair_bases = len(first[1]) + len(second[1])
                    while cursor < len(event_indexes) and int(event_indexes[cursor]) == pair_count:
                        selection_index = int(event_library[cursor])
                        library_id = selections[selection_index][0]
                        out1, out2 = outputs[library_id]
                        base_header = f"@{library_id}|{run}|{pair_count}"
                        out1.write(f"{base_header}/1\n{first[1]}\n+\n{first[3]}\n")
                        out2.write(f"{base_header}/2\n{second[1]}\n+\n{second[3]}\n")
                        written[library_id]["component_pairs"][run] += 1
                        written[library_id]["component_bases"][run] += pair_bases
                        cursor += 1
                    pair_count += 1
                    base_count += pair_bases
            stream_audit = {
                "run_accession": run, "parsed_pair_count": pair_count,
                "expected_pair_count": source["source_pair_count"],
                "parsed_base_count": base_count,
                "expected_base_count": source["source_base_count"],
                "discordant_pair_ids": discordant,
                "selected_events": len(event_indexes), "written_events": cursor,
            }
            stream_audit["all_pass"] = (
                pair_count == source["source_pair_count"]
                and base_count == source["source_base_count"]
                and discordant == 0 and cursor == len(event_indexes)
            )
            source_stream_audits.append(stream_audit)
            print(f"materialized source {source_number}/6 {run}: "
                  f"{pair_count:,} pairs, {cursor:,} selected events", flush=True)

    library_audits = []
    for library in panel["libraries"]:
        library_id = library["library_id"]
        expected_by_run = {
            row["run_accession"]: row["expected_pair_count"]
            for row in library["components"]
        }
        pair_by_run = dict(sorted(written[library_id]["component_pairs"].items()))
        bases_by_run = dict(sorted(written[library_id]["component_bases"].items()))
        achieved = {
            run: bases_by_run.get(run, 0) / source_by_run[run]["genome_size"]
            for run in expected_by_run
        }
        files = []
        for mate in (1, 2):
            file_path = library_dir / f"{library_id}_R{mate}.fastq.gz"
            files.append({
                "mate": mate, "path": str(file_path), "bytes": file_path.stat().st_size,
                "sha256": file_sha256(file_path),
            })
        all_pass = pair_by_run == expected_by_run
        library_audits.append({
            "library_id": library_id, "expected_pairs_by_run": expected_by_run,
            "written_pairs_by_run": pair_by_run, "written_bases_by_run": bases_by_run,
            "achieved_coverage_by_run": achieved,
            "written_pair_count": sum(pair_by_run.values()), "files": files,
            "all_pass": all_pass,
        })
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v12b_empirical_fastq_materialization",
        "panel_sha256": file_sha256(PANEL_PATH),
        "source_file_audits": source_file_audits,
        "source_stream_audits": source_stream_audits,
        "libraries": library_audits,
    }
    payload["all_pass"] = (
        all(row["all_pass"] for row in source_file_audits)
        and all(row["all_pass"] for row in source_stream_audits)
        and all(row["all_pass"] for row in library_audits)
    )
    _write_json(path, payload)
    if not payload["all_pass"]:
        raise RuntimeError("V12b source/materialization reconciliation failed")
    return payload


def _metrics_calls(
    counts: np.ndarray, anchor_keys: list[tuple[str, str]], caller: dict,
) -> tuple[dict, list[str]]:
    metrics = {}
    for label in TARGETS.values():
        indexes = [index for index, key in enumerate(anchor_keys) if key[0] == label]
        metrics[label] = evidence_metrics(counts[indexes])
    return metrics, candidate_calls(metrics, caller)


def _parse_materialized_batch(left, right, batch_size: int = 2000):
    batch, pairs_by_run, bases_by_run = [], Counter(), Counter()
    while True:
        first, second = _read_fastq_record(left), _read_fastq_record(right)
        if first is None and second is None:
            break
        if first is None or second is None or _pair_name(first[0]) != _pair_name(second[0]):
            raise ValueError("materialized mate records do not reconcile")
        fields = _pair_name(first[0]).split("|")
        if len(fields) != 3:
            raise ValueError("materialized header lacks source provenance")
        run = fields[1]
        pairs_by_run[run] += 1
        bases_by_run[run] += len(first[1]) + len(second[1])
        batch.append((first[1], second[1]))
        if len(batch) == batch_size:
            yield batch, pairs_by_run, bases_by_run
            batch, pairs_by_run, bases_by_run = [], Counter(), Counter()
    if batch:
        yield batch, pairs_by_run, bases_by_run


def evaluate_libraries(panel: dict, materialization: dict) -> list[dict]:
    v8 = json.loads(V8_PANEL.read_text())
    marker_codes, marker_anchor, marker_island, anchor_keys = _marker_index(v8)
    oracle = ExactPatternOracle(marker_codes, marker_anchor, marker_island,
                                len(anchor_keys))
    materialized = {row["library_id"]: row for row in materialization["libraries"]}
    rows = []
    for number, library in enumerate(panel["libraries"], start=1):
        library_id = library["library_id"]
        numeric = np.zeros(len(anchor_keys), dtype=np.int64)
        independent = np.zeros(len(anchor_keys), dtype=np.int64)
        parsed_pairs, parsed_bases = Counter(), Counter()
        paths = [LIBRARY_DIR / f"{library_id}_R{mate}.fastq.gz" for mate in (1, 2)]
        with gzip.open(paths[0], "rt") as left, gzip.open(paths[1], "rt") as right:
            for batch, pair_counts, base_counts in _parse_materialized_batch(left, right):
                numeric += scan_pairs_variable(
                    batch, marker_codes, marker_anchor, marker_island, len(anchor_keys)
                )
                independent += oracle.count_pairs(batch)
                parsed_pairs.update(pair_counts); parsed_bases.update(base_counts)
        numeric_metrics, numeric_calls = _metrics_calls(numeric, anchor_keys, panel["caller"])
        oracle_metrics, oracle_calls = _metrics_calls(
            independent, anchor_keys, panel["caller"]
        )
        expected = set(library["expected_labels"])
        absent = sorted(set(TARGETS.values()) - expected)
        unexpected = sorted(set(numeric_calls) & set(absent))
        missing = sorted(expected - set(numeric_calls))
        row = {
            "library_id": library_id, "run_order": library["run_order"],
            "category": library["category"],
            "biological_unit": library["biological_unit"],
            "target_label": library["target_label"],
            "target_coverage": library["target_coverage"],
            "technical_replicate": library["technical_replicate"],
            "expected_labels": library["expected_labels"], "absent_labels": absent,
            "numeric_calls": numeric_calls, "oracle_calls": oracle_calls,
            "numeric_metrics": numeric_metrics,
            "numeric_anchor_counts": numeric.tolist(),
            "oracle_anchor_counts": independent.tolist(),
            "missing_expected_labels": missing, "unexpected_absent_labels": unexpected,
            "missing_call_attribution": {
                label: failure_reasons(numeric_metrics[label], panel["caller"])
                for label in missing
            },
            "unexpected_call_attribution": {
                label: numeric_metrics[label] for label in unexpected
            },
            "parsed_pairs_by_run": dict(sorted(parsed_pairs.items())),
            "parsed_bases_by_run": dict(sorted(parsed_bases.items())),
        }
        expected_materialized = materialized[library_id]
        row["numeric_oracle_exact"] = (
            np.array_equal(numeric, independent)
            and numeric_calls == oracle_calls and numeric_metrics == oracle_metrics
        )
        row["parsed_materialized_exact"] = (
            row["parsed_pairs_by_run"] == expected_materialized["written_pairs_by_run"]
            and row["parsed_bases_by_run"] == expected_materialized["written_bases_by_run"]
        )
        rows.append(row)
        print(f"evaluated library {number}/38 {library_id}: calls={numeric_calls}",
              flush=True)
    return rows


def aggregate_decision(panel: dict, materialization: dict, libraries: list[dict]) -> dict:
    positives = [row for row in libraries if row["category"] == "positive"]
    units = sorted({row["biological_unit"] for row in positives})
    sensitivity = []
    for unit in units:
        for coverage in (1.0, 0.5, 0.25):
            selected = [row for row in positives
                        if row["biological_unit"] == unit
                        and row["target_coverage"] == coverage]
            label = selected[0]["target_label"]
            called = sum(label in row["numeric_calls"] for row in selected)
            sensitivity.append({
                "biological_unit": unit, "target_label": label,
                "target_coverage": coverage, "called_replicates": called,
                "total_replicates": len(selected),
            })
    one_x = all(row["called_replicates"] == 3 for row in sensitivity
                if row["target_coverage"] == 1.0)
    half_x = all(row["called_replicates"] >= 2 for row in sensitivity
                 if row["target_coverage"] == 0.5)
    absent_calls = sum(len(row["unexpected_absent_labels"]) for row in libraries)
    gates = {
        "source_and_materialization_all_pass": bool(materialization["all_pass"]),
        "parsed_materialized_exact_all": all(
            row["parsed_materialized_exact"] for row in libraries
        ),
        "numeric_oracle_exact_all": all(row["numeric_oracle_exact"] for row in libraries),
        "one_x_all_units_three_of_three": one_x,
        "half_x_all_units_at_least_two_of_three": half_x,
        "zero_absent_label_calls": absent_calls == 0,
    }
    return {
        "sensitivity_by_biological_unit": sensitivity,
        "absent_label_call_count": absent_calls,
        "gates": gates, "all_gates_pass": all(gates.values()),
        "advance_to_next_closed_panel_stage": all(gates.values()),
        "advance_to_open_world_claim": False,
    }


def plot_results(result: dict) -> None:
    positives = [row for row in result["libraries"] if row["category"] == "positive"]
    sensitivity = result["sensitivity_by_biological_unit"]
    colors = {"HDE04": "#0072B2", "HDE06": "#D55E00", "negative": "#666666"}
    units = sorted({row["biological_unit"] for row in positives})
    markers = dict(zip(units, ("o", "s", "^", "D")))
    coverages = (0.25, 0.5, 1.0)
    offsets = {1: -0.015, 2: 0.0, 3: 0.015}

    plt.rcParams.update({
        "font.family": "sans-serif", "font.size": 8,
        "axes.labelsize": 9, "axes.titlesize": 9,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "legend.fontsize": 7, "pdf.fonttype": 42,
    })
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.8))
    ax = axes[0, 0]
    for unit in units:
        rows = sorted((row for row in sensitivity if row["biological_unit"] == unit),
                      key=lambda row: row["target_coverage"])
        label = rows[0]["target_label"]
        ax.plot([row["target_coverage"] for row in rows],
                [row["called_replicates"] for row in rows],
                color=colors[label], marker=markers[unit], linewidth=1,
                label=f"{label} {unit}")
    ax.axhline(3, color="#999999", linestyle=":", linewidth=0.8)
    ax.set(xlabel="Target coverage (×)", ylabel="Called technical replicates (of 3)",
           xticks=coverages, ylim=(-0.1, 3.2), yticks=(0, 1, 2, 3),
           title="A  Expected-label sensitivity")
    ax.legend(frameon=False, ncol=2)

    ax = axes[0, 1]
    for row in positives:
        label = row["target_label"]
        metrics = row["numeric_metrics"][label]
        x = row["target_coverage"] + offsets[row["technical_replicate"]]
        called = label in row["numeric_calls"]
        ax.scatter(x, metrics["anchors_with_any_phased_fragment"],
                   marker=markers[row["biological_unit"]], s=28,
                   facecolor=colors[label] if called else "white",
                   edgecolor=colors[label], linewidth=0.8)
    ax.axhline(8, color="black", linestyle="--", linewidth=0.8, label="caller threshold")
    ax.set(xlabel="Target coverage (×)", ylabel="Occupied target anchors",
           xticks=coverages, title="B  Empirical band breadth")
    ax.legend(frameon=False)

    ax = axes[1, 0]
    for row in positives:
        label = row["target_label"]
        metrics = row["numeric_metrics"][label]
        called = label in row["numeric_calls"]
        ax.scatter(metrics["anchors_with_any_phased_fragment"],
                   metrics["total_phased_fragments"],
                   marker=markers[row["biological_unit"]], s=28,
                   facecolor=colors[label] if called else "white",
                   edgecolor=colors[label], linewidth=0.8)
    for row in result["libraries"]:
        if row["category"] == "positive":
            continue
        for label in TARGETS.values():
            metrics = row["numeric_metrics"][label]
            ax.scatter(metrics["anchors_with_any_phased_fragment"],
                       metrics["total_phased_fragments"], marker="x", s=20,
                       color=colors["negative"], linewidth=0.8)
    ax.axvline(8, color="black", linestyle="--", linewidth=0.8)
    ax.axhline(8, color="black", linestyle="--", linewidth=0.8)
    ax.set(xlabel="Occupied anchors", ylabel="Phased fragments",
           title="C  Breadth–mass decision space")

    ax = axes[1, 1]
    for row in positives:
        label = row["target_label"]
        value = row["numeric_metrics"][label]["maximum_single_anchor_fraction"]
        if value is None:
            continue
        x = row["target_coverage"] + offsets[row["technical_replicate"]]
        ax.scatter(x, value, marker=markers[row["biological_unit"]], s=28,
                   facecolor=colors[label], edgecolor=colors[label], linewidth=0.8)
    ax.axhline(0.5, color="black", linestyle="--", linewidth=0.8,
               label="maximum allowed")
    ax.set(xlabel="Target coverage (×)", ylabel="Maximum single-anchor fraction",
           xticks=coverages, ylim=(-0.02, 1.02),
           title="D  Evidence concentration")
    ax.legend(frameon=False)

    for ax in axes.flat:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.suptitle("V12b empirical closed-panel caller validation", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(FIGURE_PATH, dpi=300, bbox_inches="tight")
    fig.savefig(FIGURE_PDF_PATH, bbox_inches="tight")
    plt.close(fig)


def run_validation(path: Path = RESULT_PATH) -> dict:
    panel = freeze_panel()
    materialization = materialize_libraries(panel)
    libraries = evaluate_libraries(panel, materialization)
    decision = aggregate_decision(panel, materialization, libraries)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v12b_empirical_caller_validation",
        "status": "complete" if decision["all_gates_pass"] else "complete_gate_failure",
        "panel_sha256": file_sha256(PANEL_PATH),
        "materialization_sha256": file_sha256(MATERIALIZATION_PATH),
        "libraries": libraries, **decision,
        "claim_boundary": panel["claim_boundary"],
    }
    _write_json(path, payload)
    plot_results(payload)
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-panel", action="store_true")
    parser.add_argument("--materialize", action="store_true")
    parser.add_argument("--run", action="store_true")
    args = parser.parse_args()
    if args.freeze_panel:
        panel = freeze_panel()
        print(json.dumps({
            "panel": str(PANEL_PATH), "sources": len(panel["sources"]),
            "libraries": len(panel["libraries"]),
        }, sort_keys=True))
    elif args.materialize:
        panel = freeze_panel()
        result = materialize_libraries(panel)
        print(json.dumps({"materialization": str(MATERIALIZATION_PATH),
                          "all_pass": result["all_pass"]}, sort_keys=True))
    elif args.run:
        result = run_validation()
        print(json.dumps({"result": str(RESULT_PATH),
                          "all_gates_pass": result["all_gates_pass"],
                          "advance_to_open_world_claim": False}, sort_keys=True))
    else:
        parser.error("choose --freeze-panel, --materialize or --run")


if __name__ == "__main__":
    main()
