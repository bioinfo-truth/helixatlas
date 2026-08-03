"""Full-depth FASTQ sentinel and frozen RefSeq catalog-delta audit."""

from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path

import matplotlib.pyplot as plt

from kmer_sphere_v6_identity_audit import _write_json, file_sha256
from kmer_sphere_v7_neighborhood_audit import TARGETS, _peak_rss_gb
from kmer_sphere_v8_read_validation import (
    BASE_ERROR_RATE,
    BACKGROUND_ACCESSION,
    HIGH_ERROR_RATE,
    READ_LENGTH,
    _marker_index,
)
from kmer_sphere_v9_fastq_audit import (
    V7_PANEL,
    V8_PANEL,
    V8B_SELECTION,
    _materialize_library,
    _seed,
)


SEED = 20260806
SUMMARY_PATH = Path("results/kmer_sphere_v10_refseq_assembly_summary.txt")
CATALOG_PATH = Path("results/kmer_sphere_v10_catalog_manifest.json")
PANEL_PATH = Path("results/kmer_sphere_v10_panel.json")
RESULT_PATH = Path("results/kmer_sphere_v10_validation.json")
DATA_DIR = Path("data/v10")
PREREGISTRATION = "docs/kmer-sphere-v10-preregistration.md"
MIN_GENOME_BP = 3_000_000
MAX_GENOME_BP = 5_000_000


def _summary_rows(path: Path) -> list[dict]:
    with path.open() as handle:
        for line in handle:
            if line.startswith("#assembly_accession"):
                fields = line[1:].rstrip().split("\t")
                break
        else:
            raise RuntimeError("NCBI assembly summary header is absent")
        return list(csv.DictReader(
            (line for line in handle if not line.startswith("#")),
            fieldnames=fields, delimiter="\t"
        ))


def freeze_catalog(summary_path: Path = SUMMARY_PATH,
                   output_path: Path = CATALOG_PATH) -> dict:
    if output_path.exists():
        return json.loads(output_path.read_text())
    v7 = json.loads(V7_PANEL.read_text())
    prior = {row["accession"] for row in v7["assemblies"]}
    eligible = []
    for row in _summary_rows(summary_path):
        organism_match = row["organism_name"].startswith("Segatella copri")
        historical_taxid_match = row["species_taxid"] == "165179"
        size = int(row["genome_size"])
        if ((organism_match or historical_taxid_match)
                and row["version_status"] == "latest"
                and MIN_GENOME_BP <= size <= MAX_GENOME_BP):
            eligible.append({
                "accession": row["assembly_accession"],
                "organism": row["organism_name"],
                "assembly_name": row["asm_name"],
                "assembly_level": row["assembly_level"],
                "release_date": row["seq_rel_date"],
                "genome_size": size,
                "contig_count": int(row["contig_count"]),
                "ftp_path": row["ftp_path"],
            })
    eligible.sort(key=lambda row: row["accession"])
    current = {row["accession"] for row in eligible}
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v10_refseq_catalog_freeze",
        "status": "frozen_before_catalog_delta_sequence_retrieval",
        "snapshot_date": "2026-08-02",
        "source": "NCBI RefSeq bacteria assembly_summary.txt",
        "source_sha256": file_sha256(summary_path),
        "eligibility": {
            "organism_prefix": "Segatella copri",
            "historical_species_taxid": 165179,
            "version_status": "latest",
            "minimum_genome_bp": MIN_GENOME_BP,
            "maximum_genome_bp": MAX_GENOME_BP,
        },
        "v7_panel_sha256": file_sha256(V7_PANEL),
        "v7_accession_count": len(prior),
        "current_eligible_count": len(current),
        "catalog_delta_accessions": sorted(current - prior),
        "no_longer_current_accessions": sorted(prior - current),
        "current_eligible_assemblies": eligible,
        "sequence_retrieval_authorized": bool(current - prior),
    }
    _write_json(output_path, payload)
    return payload


def _component(accession: str, coverage: float, genome_sizes: dict) -> dict:
    return {
        "accession": accession,
        "coverage": coverage,
        "weight": coverage * genome_sizes[accession],
    }


def _panel_libraries(v8: dict, v7: dict) -> list[dict]:
    sizes = {row["accession"]: row["genome_size"] for row in v7["assemblies"]}
    reps = v8["selection"]["representatives"]
    rows = []

    def add(library_id, category, condition, components, error=BASE_ERROR_RATE,
            expected=None, control=None, full_depth=True):
        pair_count = (sum(round(c["coverage"] * sizes[c["accession"]]
                                / (2 * READ_LENGTH)) for c in components)
                      if full_depth else 10_000)
        rows.append({
            "library_id": library_id,
            "category": category,
            "condition": condition,
            "components": components,
            "error_rate": error,
            "expected_labels": expected or [],
            "control": control,
            "seed": _seed(f"v10:{library_id}"),
            "uniform_pairs": pair_count,
            "full_depth": full_depth,
        })

    for label, accessions in reps.items():
        accession = accessions[0]
        for condition, minor, error in (
            ("standard", 3.0, BASE_ERROR_RATE),
            ("low", 0.5, BASE_ERROR_RATE),
            ("high_error", 3.0, HIGH_ERROR_RATE),
        ):
            components = [
                _component(accession, minor, sizes),
                _component(BACKGROUND_ACCESSION, 10.0 - minor, sizes),
            ]
            add(f"{label}_{condition}", "sentinel_positive", condition,
                components, error, [label])
    hde04, hde06 = reps["HDE04"][0], reps["HDE06"][0]
    add("dual", "sentinel_dual", "dual", [
        _component(hde04, 1.5, sizes),
        _component(hde06, 1.5, sizes),
        _component(BACKGROUND_ACCESSION, 7.0, sizes),
    ], expected=["HDE04", "HDE06"])
    add("background", "sentinel_negative", "background",
        [_component(BACKGROUND_ACCESSION, 10.0, sizes)])
    for label in TARGETS.values():
        for kind in ("broad_eight", "one_anchor", "two_anchor"):
            add(f"control_{kind}_{label}", "mechanism_control", kind,
                [_component(BACKGROUND_ACCESSION, 10.0, sizes)],
                expected=[label] if kind == "broad_eight" else [],
                control={"type": kind, "target": label}, full_depth=False)
    rows.sort(key=lambda row: (_seed(f"v10-order:{row['library_id']}"), row["library_id"]))
    for index, row in enumerate(rows):
        row["run_order"] = index
    return rows


def prepare_panel(catalog_path: Path = CATALOG_PATH,
                  panel_path: Path = PANEL_PATH) -> dict:
    if panel_path.exists():
        return json.loads(panel_path.read_text())
    catalog = json.loads(catalog_path.read_text())
    if catalog["status"] != "frozen_before_catalog_delta_sequence_retrieval":
        raise RuntimeError("catalog was not frozen before sequence retrieval")
    v8 = json.loads(V8_PANEL.read_text())
    v7 = json.loads(V7_PANEL.read_text())
    selection = json.loads(V8B_SELECTION.read_text())
    if selection["selected_candidate"]["candidate_id"] != "sparse_o8_t8_c050":
        raise RuntimeError("V8b caller changed")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v10_full_depth_and_catalog_delta",
        "status": "frozen_before_v10_fastq_generation",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {
            "catalog_manifest_sha256": file_sha256(catalog_path),
            "v8_panel_sha256": file_sha256(V8_PANEL),
            "v8b_selection_sha256": file_sha256(V8B_SELECTION),
        },
        "caller": selection["selected_candidate"],
        "catalog_delta_accessions": catalog["catalog_delta_accessions"],
        "catalog_stage_predeclared_status": (
            "eligible_for_sequence_retrieval" if catalog["catalog_delta_accessions"]
            else "not_evaluable_empty_registered_delta"
        ),
        "libraries": _panel_libraries(v8, v7),
    }
    _write_json(panel_path, payload)
    return payload


def _plot(payload: dict, path: Path):
    biological = [row for row in payload["libraries"] if row["full_depth"]]
    figure, axes = plt.subplots(1, 2, figsize=(10, 4.3))
    axes[0].bar([row["library_id"] for row in biological],
                [row["parsed_pairs"] for row in biological], color="#377eb8")
    axes[0].tick_params(axis="x", rotation=55)
    axes[0].set(title="Full-depth materialized libraries", ylabel="read pairs")
    gates = payload["full_depth_gates"]
    labels = list(gates)
    axes[1].barh(labels, [int(gates[key]) for key in labels], color="#4daf4a")
    axes[1].set_xlim(0, 1.05); axes[1].set_xticks([0, 1], ["fail", "pass"])
    axes[1].set(title="Frozen full-depth gates")
    figure.suptitle("V10 full-depth FASTQ; catalog delta = 0")
    figure.tight_layout(); figure.savefig(path, dpi=180); plt.close(figure)


def run(panel_path: Path = PANEL_PATH, outdir: Path = Path("results"),
        data_dir: Path = DATA_DIR) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    if panel["status"] != "frozen_before_v10_fastq_generation":
        raise RuntimeError("V10 panel is not frozen")
    v8 = json.loads(V8_PANEL.read_text()); v8["caller"] = panel["caller"]
    v7 = json.loads(V7_PANEL.read_text())
    row_by_accession = {row["accession"]: row for row in v7["assemblies"]}
    marker_index = _marker_index(v8)
    libraries = [_materialize_library(row, row_by_accession, v8, marker_index, data_dir)
                 for row in panel["libraries"]]
    full = [row for row in libraries if row["full_depth"]]
    broad = [row for row in libraries if row["condition"] == "broad_eight"]
    narrow = [row for row in libraries if row["condition"] in {"one_anchor", "two_anchor"}]
    gates = {
        "completed_libraries": len(libraries) == 14,
        "pair_counts_exact": all(r["manifest_pairs"] == r["parsed_pairs"] for r in libraries),
        "anchor_counts_exact": all(r["anchor_counts_exact"] for r in libraries),
        "calls_exact": all(r["truth_calls"] == r["fastq_calls"] for r in libraries),
        "full_depth_truth_calls": all(r["fastq_calls"] == sorted(r["expected_labels"])
                                      for r in full),
        "broad_controls_call": len(broad) == 2 and all(
            r["fastq_calls"] == r["expected_labels"] for r in broad),
        "narrow_controls_abstain": len(narrow) == 4 and all(
            not r["fastq_calls"] for r in narrow),
        "peak_rss_below_16gb": _peak_rss_gb() < 16.0,
    }
    full_pass = all(gates.values())
    delta = panel["catalog_delta_accessions"]
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v10_full_depth_and_catalog_delta",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "full_depth_gates": gates,
        "full_depth_all_pass": full_pass,
        "catalog_delta_count": len(delta),
        "catalog_stage_decision": (
            "not_evaluable_empty_registered_delta" if not delta else "evaluated"
        ),
        "open_world_all_pass": None if not delta else False,
        "advance_to_open_world_claim": False,
        "advance_to_future_nonempty_catalog_delta": full_pass,
        "libraries": libraries,
        "resource": {"elapsed_seconds": time.perf_counter() - started,
                     "peak_rss_gb": _peak_rss_gb()},
        "limitations": [
            "The registered RefSeq delta contained zero newly eligible genomes, so open-world performance is not evaluable.",
            "Full-depth libraries remain simulated and do not model indels or empirical quality-dependent errors.",
            "The full-depth sentinels use known genomes and are technical/biological replay, not new biological replication.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    _write_json(outdir / RESULT_PATH.name, payload)
    _plot(payload, outdir / "kmer_sphere_v10_summary.png")
    print(json.dumps({"full_depth_all_pass": full_pass,
        "catalog_stage_decision": payload["catalog_stage_decision"],
        "libraries": len(libraries), "elapsed_seconds": payload["resource"]["elapsed_seconds"]}, indent=2))
    return payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-catalog", action="store_true")
    parser.add_argument("--prepare-panel", action="store_true")
    parser.add_argument("--summary", type=Path, default=SUMMARY_PATH)
    parser.add_argument("--catalog", type=Path, default=CATALOG_PATH)
    parser.add_argument("--panel", type=Path, default=PANEL_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR)
    args = parser.parse_args()
    if args.freeze_catalog:
        result = freeze_catalog(args.summary, args.catalog)
        print(json.dumps({"current": result["current_eligible_count"],
            "delta": len(result["catalog_delta_accessions"]),
            "no_longer_current": len(result["no_longer_current_accessions"])}, indent=2))
    elif args.prepare_panel:
        panel = prepare_panel(args.catalog, args.panel)
        print(json.dumps({"libraries": len(panel["libraries"]),
            "catalog_stage": panel["catalog_stage_predeclared_status"]}, indent=2))
    else:
        run(args.panel, args.outdir, args.data_dir)


if __name__ == "__main__":
    main()
