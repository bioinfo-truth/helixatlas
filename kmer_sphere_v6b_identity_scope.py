"""Nearest-neighbor terminal-versus-pair-clade identity-scope audit for v6b."""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import time
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import (
    ANCHOR_BP,
    MARKER_K,
    MIN_ANCHOR_SEPARATION,
    MIN_ISLAND_START_SEPARATION,
    MIN_MARKER_SPAN,
    _islands_in_window,
    _overlaps,
    _positions_for_markers,
    _write_json,
    _write_json_gz,
    canonical_codes,
    file_sha256,
    genome_sketch,
    load_fasta,
    marker_hits,
    merge_marker_islands,
    prior_exclusion_masks,
    select_anchor_windows,
    sketch_distance,
)


SPECIES_TAXID = 165179
MIN_GENOME_BP = 3_000_000
MAX_GENOME_BP = 5_000_000
MAX_CHALLENGE_CONTIGS = 100
MAX_ADVERSARIAL_CONTIGS = 500
MIN_MARKERS_PER_ISLAND = 3
MIN_SURVIVING_ANCHORS = 12
MIN_ANCHOR_SURVIVAL = 0.80
PREREGISTRATION = "docs/kmer-sphere-v6b-identity-scope-preregistration.md"
API_URL = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/"
    f"{SPECIES_TAXID}/dataset_report"
)
BASE_PANEL_PATH = Path("results/kmer_sphere_v6_identity_anchor_panel.json")
PANEL_PATH = Path("results/kmer_sphere_v6b_identity_scope_panel.json")
EXPECTED_CHALLENGE = {
    "GCF_052349145.1",
    "GCF_052350985.1",
    "GCF_052356565.1",
    "GCF_052370395.1",
    "GCF_964244035.1",
}
PAIRS = {
    "HDE06--1A8_2": ("GCF_019249655.2", "GCF_051861805.1"),
    "HDE04--Ncuspy_516": ("GCF_019249805.2", "GCF_054890165.1"),
}
LABELS = {
    "GCF_019249655.2": "HDE06",
    "GCF_051861805.1": "1A8_2",
    "GCF_019249805.2": "HDE04",
    "GCF_054890165.1": "Ncuspy_516",
}


@dataclass(frozen=True)
class EdgeDefinition:
    edge_id: str
    edge_type: str
    pair_id: str
    members: tuple[str, ...]


def edge_definitions() -> list[EdgeDefinition]:
    output: list[EdgeDefinition] = []
    for pair_id, members in PAIRS.items():
        for member in members:
            output.append(
                EdgeDefinition(
                    edge_id=f"{LABELS[member]}_terminal",
                    edge_type="terminal",
                    pair_id=pair_id,
                    members=(member,),
                )
            )
        output.append(
            EdgeDefinition(
                edge_id=f"{pair_id}_pair_clade",
                edge_type="pair_clade",
                pair_id=pair_id,
                members=members,
            )
        )
    return output


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-panel", action="store_true")
    parser.add_argument("--refresh-panel", action="store_true")
    parser.add_argument("--panel", type=Path, default=PANEL_PATH)
    parser.add_argument("--base-panel", type=Path, default=BASE_PANEL_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    return parser.parse_args()


def _canonical_json_sha256(value: object) -> str:
    raw = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(raw).hexdigest()


def fetch_dataset_reports() -> list[dict]:
    reports: list[dict] = []
    page_token: str | None = None
    expected_total: int | None = None
    while True:
        query: dict[str, object] = {"page_size": 1000}
        if page_token:
            query["page_token"] = page_token
        request = urllib.request.Request(
            f"{API_URL}?{urllib.parse.urlencode(query)}",
            headers={"User-Agent": "helixatlas-v6b/1.0"},
        )
        with urllib.request.urlopen(request, timeout=120) as handle:
            payload = json.load(handle)
        reports.extend(payload.get("reports", []))
        expected_total = int(payload.get("total_count", len(reports)))
        page_token = payload.get("next_page_token")
        if not page_token:
            break
    if expected_total != len(reports):
        raise RuntimeError(
            f"Incomplete NCBI API pagination: expected {expected_total}, got {len(reports)}"
        )
    return reports


def _report_accession(report: dict) -> str:
    return report.get("current_accession") or report.get("accession") or ""


def _delta_row(report: dict, panel_class: str) -> dict:
    accession = _report_accession(report)
    info = report.get("assembly_info", {})
    stats = report.get("assembly_stats", {})
    organism = report.get("organism", {})
    names = organism.get("infraspecific_names", {})
    biosample = info.get("biosample", {})
    return {
        "accession": accession,
        "assembly_level": info.get("assembly_level"),
        "assembly_name": info.get("assembly_name"),
        "biosample": biosample.get("accession"),
        "contig_count": int(stats.get("number_of_contigs", 0)),
        "fasta_path": str(
            Path("data/ncbi/v6b_catalog_delta")
            / accession
            / f"{accession}_genomic.fna.gz"
        ),
        "genome_size": int(stats.get("total_sequence_length", 0)),
        "isolate": names.get("isolate"),
        "organism": organism.get("organism_name"),
        "panel_class": panel_class,
        "release_date": info.get("release_date"),
        "strain": names.get("strain"),
        "submitter": info.get("submitter"),
    }


def prepare_panel(base_panel_path: Path, panel_path: Path, refresh: bool = False) -> dict:
    if panel_path.exists() and not refresh:
        return json.loads(panel_path.read_text())
    base_panel = json.loads(base_panel_path.read_text())
    base_accessions = {row["accession"] for row in base_panel["assemblies"]}
    reports = fetch_dataset_reports()
    current: dict[str, dict] = {}
    for report in reports:
        accession = _report_accession(report)
        stats = report.get("assembly_stats", {})
        size = int(stats.get("total_sequence_length", 0))
        if accession.startswith("GCF_") and MIN_GENOME_BP <= size <= MAX_GENOME_BP:
            current[accession] = report

    included: list[dict] = []
    excluded_over_500: list[dict] = []
    for accession, report in sorted(current.items()):
        if accession in base_accessions:
            continue
        contigs = int(report.get("assembly_stats", {}).get("number_of_contigs", 0))
        if contigs <= MAX_CHALLENGE_CONTIGS:
            included.append(_delta_row(report, "catalog_delta_challenge"))
        elif contigs <= MAX_ADVERSARIAL_CONTIGS:
            included.append(_delta_row(report, "fragmented_presence_only"))
        else:
            excluded_over_500.append(_delta_row(report, "excluded_over_500_contigs"))

    challenge = {
        row["accession"]
        for row in included
        if row["panel_class"] == "catalog_delta_challenge"
    }
    if challenge != EXPECTED_CHALLENGE:
        raise RuntimeError(
            f"Catalog-delta challenge changed: expected {sorted(EXPECTED_CHALLENGE)}, "
            f"found {sorted(challenge)}"
        )
    fragmented_count = sum(
        row["panel_class"] == "fragmented_presence_only" for row in included
    )
    if fragmented_count != 157 or len(excluded_over_500) != 1:
        raise RuntimeError(
            "Frozen catalog counts changed: expected 157 fragmented and 1 excluded, "
            f"found {fragmented_count} and {len(excluded_over_500)}"
        )

    base_submitters = {row["submitter"] for row in base_panel["assemblies"]}
    challenge_submitters = {
        row["submitter"]
        for row in included
        if row["panel_class"] == "catalog_delta_challenge"
    }
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v6b_nearest_neighbor_identity_scope",
        "status": "frozen_metadata_before_sequence_download",
        "preregistration": PREREGISTRATION,
        "api": {
            "url": API_URL,
            "page_size": 1000,
            "assembly_reports": len(reports),
            "canonical_response_sha256": _canonical_json_sha256(reports),
        },
        "eligibility": {
            "species_taxid": SPECIES_TAXID,
            "minimum_genome_bp": MIN_GENOME_BP,
            "maximum_genome_bp": MAX_GENOME_BP,
            "challenge_maximum_contigs": MAX_CHALLENGE_CONTIGS,
            "adversarial_maximum_contigs": MAX_ADVERSARIAL_CONTIGS,
            "current_refseq_accession_prefix": "GCF_",
        },
        "base_panel": {
            "path": str(base_panel_path),
            "sha256": file_sha256(base_panel_path),
            "assemblies": len(base_panel["assemblies"]),
        },
        "pairs": {key: list(value) for key, value in PAIRS.items()},
        "counts": {
            "current_3_to_5_mb_refseq_gcf": len(current),
            "catalog_delta_challenge": len(challenge),
            "fragmented_presence_only": fragmented_count,
            "excluded_over_500_contigs": len(excluded_over_500),
        },
        "challenge_submitter_overlap_with_base": sorted(
            challenge_submitters & base_submitters
        ),
        "assemblies": included,
        "excluded_over_500_contigs": excluded_over_500,
    }
    _write_json(panel_path, payload)
    return payload


def _single_copy_codes(sequences: list[str]) -> np.ndarray:
    pieces = [canonical_codes(sequence, MARKER_K) for sequence in sequences]
    values = np.concatenate(pieces) if pieces else np.asarray([], dtype=np.uint64)
    unique, counts = np.unique(values, return_counts=True)
    return unique[counts == 1]


def initial_edge_candidates(
    definition: EdgeDefinition, single_copy: dict[str, np.ndarray]
) -> np.ndarray:
    if definition.edge_type == "terminal":
        return single_copy[definition.members[0]]
    if definition.edge_type == "pair_clade":
        return np.intersect1d(
            single_copy[definition.members[0]],
            single_copy[definition.members[1]],
            assume_unique=True,
        )
    raise ValueError(f"Unknown edge type: {definition.edge_type}")


def usable_islands(positions: np.ndarray) -> list[dict]:
    return [
        island
        for island in merge_marker_islands(positions)
        if island["marker_count"] >= MIN_MARKERS_PER_ISLAND
    ]


def _window_status(islands: list[dict], window: dict) -> dict:
    items = _islands_in_window(islands, window)
    span = items[-1]["end"] - items[0]["start"] if items else 0
    start_separation = items[-1]["start"] - items[0]["start"] if items else 0
    survives = (
        len(items) >= 2
        and start_separation >= MIN_ISLAND_START_SEPARATION
        and span >= MIN_MARKER_SPAN
        and all(item["marker_count"] >= MIN_MARKERS_PER_ISLAND for item in items)
    )
    return {
        "survives": survives,
        "island_count": len(items),
        "marker_count": sum(item["marker_count"] for item in items),
        "minimum_island_marker_count": (
            min(item["marker_count"] for item in items) if items else 0
        ),
        "marker_span": span,
    }


def evaluate_edge_member(selected: list[dict]) -> dict:
    surviving = [row for row in selected if row["expanded_survives"]]
    survival = len(surviving) / len(selected) if selected else 0.0
    structure_violations = sum(
        row["expanded_island_count"] < 2
        or row["expanded_minimum_island_marker_count"] < MIN_MARKERS_PER_ISLAND
        or row["expanded_marker_span"] < MIN_MARKER_SPAN
        for row in surviving
    )
    gates = {
        "minimum_surviving_anchors": {
            "value": len(surviving),
            "threshold": MIN_SURVIVING_ANCHORS,
            "pass": len(surviving) >= MIN_SURVIVING_ANCHORS,
        },
        "expanded_survival_fraction": {
            "value": survival,
            "threshold": MIN_ANCHOR_SURVIVAL,
            "pass": survival >= MIN_ANCHOR_SURVIVAL,
        },
        "surviving_anchor_structure_violations": {
            "value": structure_violations,
            "threshold": 0,
            "pass": structure_violations == 0,
        },
        "prior_window_overlap_count": {
            "value": sum(bool(row["prior_overlap"]) for row in selected),
            "threshold": 0,
            "pass": not any(row["prior_overlap"] for row in selected),
        },
        "copy_and_panel_violations": {
            "value": sum(bool(row["copy_or_panel_violation"]) for row in selected),
            "threshold": 0,
            "pass": not any(row["copy_or_panel_violation"] for row in selected),
        },
    }
    catalog_surviving = sum(row["catalog_delta_survives"] for row in selected)
    return {
        "reference_selected_anchors": len(selected),
        "catalog_delta_surviving_anchors": catalog_surviving,
        "catalog_delta_survival_fraction": (
            catalog_surviving / len(selected) if selected else 0.0
        ),
        "expanded_surviving_anchors": len(surviving),
        "expanded_survival_fraction": survival,
        "gates": gates,
        "all_pass": all(gate["pass"] for gate in gates.values()),
    }


def choose_pair_scope(terminal_passes: list[bool], clade_passes: list[bool]) -> str:
    if len(terminal_passes) != 2 or len(clade_passes) != 2:
        raise ValueError("A pair decision requires two terminal and two clade results")
    if all(terminal_passes):
        return "terminal"
    if all(clade_passes):
        return "pair_clade"
    return "unresolved"


def _peak_rss_gb() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if platform.system() == "Darwin":
        return float(value / 1024**3)
    return float(value * 1024 / 1024**3)


def _plot_summary(edge_results: dict, pair_decisions: dict, path: Path) -> None:
    rows: list[tuple[str, str, int, int]] = []
    for edge_id, edge in edge_results.items():
        for accession, member in edge["members"].items():
            gate = member["gate_summary"]
            label = f"{LABELS[accession]}\n{edge['edge_type']}"
            rows.append(
                (
                    edge["pair_id"],
                    label,
                    gate["reference_selected_anchors"],
                    gate["expanded_surviving_anchors"],
                )
            )
    rows.sort(key=lambda row: (row[0], row[1]))
    labels = [row[1] for row in rows]
    reference = [row[2] for row in rows]
    expanded = [row[3] for row in rows]
    x = np.arange(len(rows))
    figure, axis = plt.subplots(figsize=(12, 5))
    axis.bar(x - 0.19, reference, 0.38, label="reference-selected")
    axis.bar(x + 0.19, expanded, 0.38, label="expanded-surviving")
    axis.axhline(MIN_SURVIVING_ANCHORS, color="black", linestyle="--", linewidth=1)
    axis.set_xticks(x, labels, rotation=30, ha="right")
    axis.set_ylabel("independent 150 bp anchors")
    decisions = ", ".join(f"{pair}: {scope}" for pair, scope in pair_decisions.items())
    axis.set_title(f"V6b nearest-neighbor identity scope\n{decisions}")
    axis.legend(frameon=False)
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run_audit(panel_path: Path, base_panel_path: Path, outdir: Path) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    base_panel = json.loads(base_panel_path.read_text())
    if panel["status"] != "frozen_metadata_before_sequence_download":
        raise RuntimeError("V6b panel is not the frozen pre-sequence metadata artifact")
    if panel["base_panel"]["sha256"] != file_sha256(base_panel_path):
        raise RuntimeError("V6 base panel changed after v6b metadata freeze")
    if panel["challenge_submitter_overlap_with_base"]:
        raise RuntimeError("Catalog-delta challenge submitters overlap the base panel")

    base_rows = {row["accession"]: row for row in base_panel["assemblies"]}
    focal_accessions = {accession for members in PAIRS.values() for accession in members}
    if not focal_accessions <= set(base_rows):
        raise RuntimeError("One or more frozen focal assemblies are absent from v6")

    focal_sequences: dict[str, list[str]] = {}
    focal_contig_ids: dict[str, list[str]] = {}
    single_copy: dict[str, np.ndarray] = {}
    focal_sketches: dict[str, np.ndarray] = {}
    for accession in sorted(focal_accessions):
        ids, sequences = load_fasta(Path(base_rows[accession]["fasta_path"]))
        focal_contig_ids[accession] = ids
        focal_sequences[accession] = sequences
        single_copy[accession] = _single_copy_codes(sequences)
        focal_sketches[accession] = genome_sketch(sequences)

    definitions = edge_definitions()
    candidates = {
        definition.edge_id: initial_edge_candidates(definition, single_copy)
        for definition in definitions
    }
    combined_candidates = np.unique(np.concatenate(list(candidates.values())))
    candidate_indexes = {
        edge_id: np.searchsorted(combined_candidates, values)
        for edge_id, values in candidates.items()
    }
    base_seen = {
        edge_id: np.zeros(len(values), dtype=bool)
        for edge_id, values in candidates.items()
    }
    definition_by_id = {definition.edge_id: definition for definition in definitions}
    for index, row in enumerate(base_panel["assemblies"], start=1):
        accession = row["accession"]
        _, sequences = load_fasta(Path(row["fasta_path"]))
        hits = marker_hits(combined_candidates, sequences)
        for edge_id, edge_candidates in candidates.items():
            if accession in definition_by_id[edge_id].members:
                continue
            base_seen[edge_id] |= hits[candidate_indexes[edge_id]]
        print(f"[base {index:03d}/{len(base_panel['assemblies'])}] {accession}", flush=True)

    reference_markers = {
        edge_id: values[~base_seen[edge_id]] for edge_id, values in candidates.items()
    }
    combined_reference = np.unique(np.concatenate(list(reference_markers.values())))
    reference_indexes = {
        edge_id: np.searchsorted(combined_reference, values)
        for edge_id, values in reference_markers.items()
    }
    challenge_seen = {
        edge_id: np.zeros(len(values), dtype=bool)
        for edge_id, values in reference_markers.items()
    }
    fragmented_seen = {
        edge_id: np.zeros(len(values), dtype=bool)
        for edge_id, values in reference_markers.items()
    }
    external_overlap = {edge_id: [] for edge_id in reference_markers}
    sequence_manifest: list[dict] = []
    expanded_distance_rows: dict[str, list[dict]] = {
        accession: [] for accession in focal_accessions
    }
    delta_rows = panel["assemblies"]
    for index, row in enumerate(delta_rows, start=1):
        path = Path(row["fasta_path"])
        ids, sequences = load_fasta(path)
        sketch = genome_sketch(sequences)
        hits = marker_hits(combined_reference, sequences)
        destination = (
            challenge_seen
            if row["panel_class"] == "catalog_delta_challenge"
            else fragmented_seen
        )
        for edge_id, indexes in reference_indexes.items():
            edge_hits = hits[indexes]
            destination[edge_id] |= edge_hits
            external_overlap[edge_id].append(
                {
                    "accession": row["accession"],
                    "panel_class": row["panel_class"],
                    "shared_reference_markers": int(edge_hits.sum()),
                    "fraction_of_reference_markers": (
                        float(edge_hits.mean()) if len(edge_hits) else 0.0
                    ),
                }
            )
        sequence_manifest.append(
            {
                "accession": row["accession"],
                "panel_class": row["panel_class"],
                "fasta_path": str(path),
                "fasta_sha256": file_sha256(path),
                "observed_contigs": len(ids),
                "observed_genome_bp": sum(map(len, sequences)),
                "sketch_sha256": hashlib.sha256(sketch.tobytes()).hexdigest(),
                "focal_sketch_distances": {
                    accession: sketch_distance(focal_sketches[accession], sketch)
                    for accession in sorted(focal_accessions)
                },
            }
        )
        for accession in focal_accessions:
            expanded_distance_rows[accession].append(
                {
                    "accession": row["accession"],
                    "panel_class": row["panel_class"],
                    "label": row.get("strain") or row.get("isolate") or row["assembly_name"],
                    "contig_count": row["contig_count"],
                    "sketch_distance": sketch_distance(focal_sketches[accession], sketch),
                }
            )
        print(
            f"[delta {index:03d}/{len(delta_rows)}] {row['accession']} "
            f"{row['panel_class']}",
            flush=True,
        )

    for rows in external_overlap.values():
        rows.sort(key=lambda row: (-row["shared_reference_markers"], row["accession"]))
    for rows in expanded_distance_rows.values():
        rows.sort(key=lambda row: (row["sketch_distance"], row["accession"]))

    catalog_markers = {
        edge_id: values[~challenge_seen[edge_id]]
        for edge_id, values in reference_markers.items()
    }
    expanded_markers = {
        edge_id: reference_markers[edge_id][
            ~(challenge_seen[edge_id] | fragmented_seen[edge_id])
        ]
        for edge_id in reference_markers
    }

    tables: dict[str, dict] = {}
    edge_results: dict[str, dict] = {}
    for definition in definitions:
        edge_id = definition.edge_id
        member_tables: dict[str, dict] = {}
        member_results: dict[str, dict] = {}
        for accession in definition.members:
            sequences = focal_sequences[accession]
            contig_lengths = [len(sequence) for sequence in sequences]
            reference_positions = _positions_for_markers(
                sequences, reference_markers[edge_id]
            )
            catalog_positions = _positions_for_markers(sequences, catalog_markers[edge_id])
            expanded_positions = _positions_for_markers(
                sequences, expanded_markers[edge_id]
            )
            reference_islands = [usable_islands(value) for value in reference_positions]
            catalog_islands = [usable_islands(value) for value in catalog_positions]
            expanded_islands = [usable_islands(value) for value in expanded_positions]
            if LABELS[accession] in {"HDE04", "HDE06"}:
                masks, exclusion_provenance = prior_exclusion_masks(LABELS[accession])
            else:
                masks, exclusion_provenance = {}, []
            selected = select_anchor_windows(reference_islands, contig_lengths, masks)
            for anchor_index, row in enumerate(selected):
                contig_index = row["contig_index"]
                catalog = _window_status(catalog_islands[contig_index], row)
                expanded = _window_status(expanded_islands[contig_index], row)
                row.update(
                    {
                        "anchor_id": (
                            f"{edge_id}_{LABELS[accession]}_{anchor_index:04d}"
                        ),
                        "contig_id": focal_contig_ids[accession][contig_index],
                        "catalog_delta_survives": catalog["survives"],
                        "catalog_delta_island_count": catalog["island_count"],
                        "catalog_delta_marker_count": catalog["marker_count"],
                        "catalog_delta_minimum_island_marker_count": catalog[
                            "minimum_island_marker_count"
                        ],
                        "catalog_delta_marker_span": catalog["marker_span"],
                        "expanded_survives": expanded["survives"],
                        "expanded_island_count": expanded["island_count"],
                        "expanded_marker_count": expanded["marker_count"],
                        "expanded_minimum_island_marker_count": expanded[
                            "minimum_island_marker_count"
                        ],
                        "expanded_marker_span": expanded["marker_span"],
                        "prior_overlap": _overlaps(
                            (row["start"], row["end"]), masks.get(contig_index, [])
                        ),
                        "copy_or_panel_violation": False,
                        "sequence_sha256": hashlib.sha256(
                            sequences[contig_index][row["start"] : row["end"]].encode()
                        ).hexdigest(),
                    }
                )
            gate_summary = evaluate_edge_member(selected)
            member_tables[accession] = {
                "label": LABELS[accession],
                "reference_islands": reference_islands,
                "catalog_delta_surviving_islands": catalog_islands,
                "expanded_surviving_islands": expanded_islands,
                "selected_anchors": selected,
                "prior_exclusions": exclusion_provenance,
            }
            member_results[accession] = {
                "label": LABELS[accession],
                "genome_bp": sum(contig_lengths),
                "contigs": len(sequences),
                "gate_summary": gate_summary,
            }
        tables[edge_id] = {
            "edge_type": definition.edge_type,
            "pair_id": definition.pair_id,
            "members": member_tables,
        }
        edge_results[edge_id] = {
            "edge_type": definition.edge_type,
            "pair_id": definition.pair_id,
            "member_accessions": list(definition.members),
            "initial_candidate_markers": len(candidates[edge_id]),
            "reference_panel_markers": len(reference_markers[edge_id]),
            "catalog_delta_surviving_markers": len(catalog_markers[edge_id]),
            "expanded_surviving_markers": len(expanded_markers[edge_id]),
            "external_marker_overlap": external_overlap[edge_id],
            "members": member_results,
        }

    pair_decisions: dict[str, str] = {}
    for pair_id, members in PAIRS.items():
        terminal_passes = [
            edge_results[f"{LABELS[member]}_terminal"]["members"][member][
                "gate_summary"
            ]["all_pass"]
            for member in members
        ]
        clade_id = f"{pair_id}_pair_clade"
        clade_passes = [
            edge_results[clade_id]["members"][member]["gate_summary"]["all_pass"]
            for member in members
        ]
        pair_decisions[pair_id] = choose_pair_scope(terminal_passes, clade_passes)

    outdir.mkdir(parents=True, exist_ok=True)
    table_path = outdir / "kmer_sphere_v6b_identity_scope_tables.json.gz"
    manifest_path = outdir / "kmer_sphere_v6b_identity_scope_sequence_manifest.json"
    _write_json_gz(table_path, tables)
    _write_json(
        manifest_path,
        {
            "schema_version": 1,
            "experiment": "kmer_sphere_v6b_nearest_neighbor_identity_scope",
            "panel_sha256": file_sha256(panel_path),
            "assemblies": sequence_manifest,
        },
    )
    advance = all(scope != "unresolved" for scope in pair_decisions.values())
    result = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v6b_nearest_neighbor_identity_scope",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "parameters": {
            "marker_k": MARKER_K,
            "anchor_bp": ANCHOR_BP,
            "minimum_markers_per_island": MIN_MARKERS_PER_ISLAND,
            "minimum_islands": 2,
            "minimum_island_start_separation": MIN_ISLAND_START_SEPARATION,
            "minimum_marker_span": MIN_MARKER_SPAN,
            "minimum_anchor_separation": MIN_ANCHOR_SEPARATION,
            "minimum_surviving_anchors": MIN_SURVIVING_ANCHORS,
            "minimum_anchor_survival": MIN_ANCHOR_SURVIVAL,
        },
        "panel": {
            "base_assemblies": len(base_panel["assemblies"]),
            "catalog_delta_challenge": panel["counts"]["catalog_delta_challenge"],
            "fragmented_presence_only": panel["counts"]["fragmented_presence_only"],
            "panel_sha256": file_sha256(panel_path),
            "sequence_manifest_sha256": file_sha256(manifest_path),
            "tables_sha256": file_sha256(table_path),
        },
        "edges": edge_results,
        "catalog_delta_nearest_neighbors": {
            LABELS[accession]: rows[:10]
            for accession, rows in sorted(expanded_distance_rows.items())
        },
        "pair_scope_decisions": pair_decisions,
        "advance_to_read_validation": advance,
        "resource": {
            "elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": _peak_rss_gb(),
        },
        "limitations": [
            "Finite-panel absence does not prove global strain uniqueness.",
            "The focal pairs are operational sketch neighbors, not recombination-aware phylogenetic clades.",
            "Fragmented assemblies provide presence-only invalidation; their absences are not confirming evidence.",
            "The five catalog-delta assemblies span only two new submitter cohorts and are not a temporal validation cohort.",
            "Coordinate feasibility does not establish read-level sensitivity, specificity, or abundance calibration.",
        ],
    }
    result_path = outdir / "kmer_sphere_v6b_identity_scope_audit.json"
    _write_json(result_path, result)
    _plot_summary(
        edge_results,
        pair_decisions,
        outdir / "kmer_sphere_v6b_identity_scope_summary.png",
    )
    print(json.dumps({"result": str(result_path), "pair_scopes": pair_decisions}, indent=2))
    return result


def main() -> None:
    args = parse_args()
    if args.prepare_panel:
        panel = prepare_panel(args.base_panel, args.panel, args.refresh_panel)
        print(
            json.dumps(
                {
                    "panel": str(args.panel),
                    "status": panel["status"],
                    "counts": panel["counts"],
                },
                indent=2,
            )
        )
        return
    run_audit(args.panel, args.base_panel, args.outdir)


if __name__ == "__main__":
    main()
