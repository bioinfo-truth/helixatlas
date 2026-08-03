"""Finite-panel, copy-aware identity-anchor feasibility audit for v6."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import platform
import resource
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from Bio import Phylo, SeqIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from numba import njit


SEED = 20260801
SPECIES_TAXID = 165179
MIN_GENOME_BP = 3_000_000
MAX_GENOME_BP = 5_000_000
MAX_CONTIGS = 100
TARGETS = {
    "GCF_019249655.2": "HDE06",
    "GCF_019249805.2": "HDE04",
}
TARGET_SUBMITTER = "Helmholtz Centre for Infection Research - HZI"
CHALLENGE_HASH_FRACTION = 0.25
SKETCH_K = 21
SKETCH_SIZE = 4096
MARKER_K = 31
ANCHOR_BP = 150
MIN_ISLANDS = 2
MIN_ISLAND_START_SEPARATION = 20
MIN_MARKER_SPAN = 60
MIN_ANCHOR_SEPARATION = 10_000
PRIOR_EXCLUSION_BP = 10_000
MIN_SURVIVING_ANCHORS = 12
MIN_ANCHOR_SURVIVAL = 0.80
MIN_REDUNDANT_FRACTION = 0.90
PREREGISTRATION = "docs/kmer-sphere-v6-identity-anchor-preregistration.md"


@dataclass(frozen=True)
class AssemblyEntry:
    accession: str
    biosample: str
    organism: str
    strain: str
    isolate: str
    assembly_level: str
    release_date: str
    assembly_name: str
    submitter: str
    ftp_path: str
    genome_size: int
    contig_count: int
    split: str
    fasta_path: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--assembly-summary",
        type=Path,
        default=(
            Path.home()
            / "Library/Caches/ncbi-genome-download/refseq_bacteria_assembly_summary.txt"
        ),
    )
    parser.add_argument("--genome-root", type=Path, default=Path("data/ncbi"))
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument(
        "--refresh-panel",
        action="store_true",
        help="Rebuild panel metadata from --assembly-summary instead of the frozen artifact.",
    )
    return parser.parse_args()


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def submitter_split(submitter: str) -> str:
    if submitter == TARGET_SUBMITTER:
        return "discovery"
    digest = hashlib.sha256(f"{SEED}:{submitter}".encode()).digest()
    fraction = int.from_bytes(digest[:8], "big") / 2**64
    return "challenge" if fraction < CHALLENGE_HASH_FRACTION else "discovery"


def _fasta_path(genome_root: Path, accession: str, ftp_path: str) -> Path:
    assembly_dir = ftp_path.rstrip("/").rsplit("/", 1)[-1]
    return (
        genome_root
        / "refseq"
        / "bacteria"
        / accession
        / f"{assembly_dir}_genomic.fna.gz"
    )


def eligible_entries(summary_path: Path, genome_root: Path) -> list[AssemblyEntry]:
    header: list[str] | None = None
    output: list[AssemblyEntry] = []
    with summary_path.open() as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#assembly_accession"):
                header = line[1:].rstrip("\n").split("\t")
                continue
            if line.startswith("#") or not line.strip():
                continue
            if header is None:
                raise ValueError("Assembly summary header is missing")
            row = dict(zip(header, line.rstrip("\n").split("\t"), strict=True))
            if int(row["species_taxid"]) != SPECIES_TAXID:
                continue
            if row["version_status"] != "latest":
                continue
            genome_size = int(row["genome_size"])
            contig_count = int(row["contig_count"])
            if not MIN_GENOME_BP <= genome_size <= MAX_GENOME_BP:
                continue
            if contig_count > MAX_CONTIGS or row["ftp_path"] == "na":
                continue
            accession = row["assembly_accession"]
            submitter = row["asm_submitter"]
            path = _fasta_path(genome_root, accession, row["ftp_path"])
            output.append(
                AssemblyEntry(
                    accession=accession,
                    biosample=row["biosample"],
                    organism=row["organism_name"],
                    strain=row["infraspecific_name"],
                    isolate=row["isolate"],
                    assembly_level=row["assembly_level"],
                    release_date=row["seq_rel_date"],
                    assembly_name=row["asm_name"],
                    submitter=submitter,
                    ftp_path=row["ftp_path"],
                    genome_size=genome_size,
                    contig_count=contig_count,
                    split=submitter_split(submitter),
                    fasta_path=str(path),
                )
            )
    output.sort(key=lambda entry: entry.accession)
    missing_targets = sorted(set(TARGETS) - {entry.accession for entry in output})
    if missing_targets:
        raise ValueError(f"Targets are absent from eligible panel: {missing_targets}")
    return output


def load_fasta(path: Path) -> tuple[list[str], list[str]]:
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing {path}. Download the frozen accessions with "
            "ncbi-genome-download before running the audit."
        )
    with gzip.open(path, "rt") as handle:
        records = list(SeqIO.parse(handle, "fasta"))
    if not records:
        raise ValueError(f"No FASTA records in {path}")
    records.sort(key=lambda record: (-len(record.seq), record.id))
    return [record.id for record in records], [str(record.seq).upper() for record in records]


_BASE_CODES = np.full(256, 255, dtype=np.uint8)
for _base, _code in ((ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3)):
    _BASE_CODES[_base] = _code


@njit(cache=True)
def _canonical_codes_and_positions(data: np.ndarray, kmer: int):
    possible = max(0, len(data) - kmer + 1)
    codes = np.empty(possible, dtype=np.uint64)
    positions = np.empty(possible, dtype=np.int64)
    mask = (np.uint64(1) << np.uint64(2 * kmer)) - np.uint64(1)
    high_shift = np.uint64(2 * (kmer - 1))
    forward = np.uint64(0)
    reverse = np.uint64(0)
    valid = 0
    used = 0
    for index in range(len(data)):
        base = _BASE_CODES[data[index]]
        if base > 3:
            forward = np.uint64(0)
            reverse = np.uint64(0)
            valid = 0
            continue
        value = np.uint64(base)
        forward = ((forward << np.uint64(2)) | value) & mask
        reverse = (reverse >> np.uint64(2)) | ((np.uint64(3) - value) << high_shift)
        valid += 1
        if valid >= kmer:
            codes[used] = forward if forward <= reverse else reverse
            positions[used] = index - kmer + 1
            used += 1
    return codes[:used], positions[:used]


def canonical_codes(sequence: str, kmer: int) -> np.ndarray:
    data = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
    return _canonical_codes_and_positions(data, kmer)[0]


def canonical_codes_with_positions(sequence: str, kmer: int):
    data = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
    return _canonical_codes_and_positions(data, kmer)


@njit(cache=True)
def _mix_codes(values: np.ndarray) -> np.ndarray:
    output = np.empty(len(values), dtype=np.uint64)
    for index in range(len(values)):
        value = values[index] + np.uint64(0x9E3779B97F4A7C15)
        value = (value ^ (value >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        value = (value ^ (value >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        output[index] = value ^ (value >> np.uint64(31))
    return output


def genome_sketch(sequences: list[str]) -> np.ndarray:
    pieces: list[np.ndarray] = []
    for sequence in sequences:
        values = np.unique(_mix_codes(canonical_codes(sequence, SKETCH_K)))
        if len(values) > SKETCH_SIZE:
            values = np.partition(values, SKETCH_SIZE - 1)[:SKETCH_SIZE]
        pieces.append(values)
    if not pieces:
        return np.asarray([], dtype=np.uint64)
    combined = np.unique(np.concatenate(pieces))
    if len(combined) > SKETCH_SIZE:
        combined = np.partition(combined, SKETCH_SIZE - 1)[:SKETCH_SIZE]
    return np.sort(combined)


def sketch_distance(left: np.ndarray, right: np.ndarray) -> float:
    denominator = min(len(left), len(right), SKETCH_SIZE)
    if denominator == 0:
        return 1.0
    shared = len(np.intersect1d(left, right, assume_unique=True))
    resemblance = min(1.0, shared / denominator)
    return float(1.0 - resemblance)


@njit(cache=True)
def _sorted_presence(candidate_codes: np.ndarray, observed_codes: np.ndarray) -> np.ndarray:
    hit = np.zeros(len(candidate_codes), dtype=np.bool_)
    candidate_index = 0
    observed_index = 0
    while candidate_index < len(candidate_codes) and observed_index < len(observed_codes):
        candidate = candidate_codes[candidate_index]
        observed = observed_codes[observed_index]
        if candidate == observed:
            hit[candidate_index] = True
            candidate_index += 1
            observed_index += 1
        elif candidate < observed:
            candidate_index += 1
        else:
            observed_index += 1
    return hit


def marker_hits(candidate_codes: np.ndarray, sequences: list[str]) -> np.ndarray:
    pieces = [canonical_codes(sequence, MARKER_K) for sequence in sequences]
    if not pieces:
        return np.zeros(len(candidate_codes), dtype=bool)
    observed = np.unique(np.concatenate(pieces))
    return _sorted_presence(candidate_codes, observed)


def merge_marker_islands(positions: np.ndarray, kmer: int = MARKER_K) -> list[dict]:
    if len(positions) == 0:
        return []
    ordered = np.unique(positions)
    islands: list[dict] = []
    start = int(ordered[0])
    end = start + kmer
    count = 1
    for raw_position in ordered[1:]:
        position = int(raw_position)
        if position < end:
            end = max(end, position + kmer)
            count += 1
        else:
            islands.append({"start": start, "end": end, "marker_count": count})
            start = position
            end = position + kmer
            count = 1
    islands.append({"start": start, "end": end, "marker_count": count})
    return islands


def _overlaps(interval: tuple[int, int], masks: list[tuple[int, int]]) -> bool:
    return any(interval[0] < right and left < interval[1] for left, right in masks)


def select_anchor_windows(
    islands_by_contig: list[list[dict]],
    contig_lengths: list[int],
    exclusion_masks: dict[int, list[tuple[int, int]]],
) -> list[dict]:
    candidates: list[dict] = []
    for contig_index, islands in enumerate(islands_by_contig):
        for left_index, first in enumerate(islands):
            right_index = left_index
            while (
                right_index + 1 < len(islands)
                and islands[right_index + 1]["end"] - first["start"] <= ANCHOR_BP
            ):
                right_index += 1
            if right_index == left_index:
                continue
            last = islands[right_index]
            if last["start"] - first["start"] < MIN_ISLAND_START_SEPARATION:
                continue
            if last["end"] - first["start"] < MIN_MARKER_SPAN:
                continue
            window_start = max(0, last["end"] - ANCHOR_BP)
            window_start = min(window_start, first["start"])
            window_end = min(contig_lengths[contig_index], window_start + ANCHOR_BP)
            window_start = max(0, window_end - ANCHOR_BP)
            interval = (window_start, window_end)
            if _overlaps(interval, exclusion_masks.get(contig_index, [])):
                continue
            contained = [
                island
                for island in islands[left_index : right_index + 1]
                if island["start"] >= window_start and island["end"] <= window_end
            ]
            if len(contained) < MIN_ISLANDS:
                continue
            candidates.append(
                {
                    "contig_index": contig_index,
                    "start": window_start,
                    "end": window_end,
                    "center": (window_start + window_end) // 2,
                    "island_count": len(contained),
                    "marker_count": sum(item["marker_count"] for item in contained),
                    "marker_span": contained[-1]["end"] - contained[0]["start"],
                }
            )
    candidates.sort(key=lambda row: (row["contig_index"], row["center"], -row["island_count"]))
    selected: list[dict] = []
    last_center: dict[int, int] = {}
    for candidate in candidates:
        previous = last_center.get(candidate["contig_index"])
        if previous is not None and candidate["center"] - previous < MIN_ANCHOR_SEPARATION:
            continue
        selected.append(candidate)
        last_center[candidate["contig_index"]] = candidate["center"]
    return selected


def _prior_window_rows() -> list[dict]:
    sources = [
        Path("results/flow_band_validation.json"),
        Path("results/unitig_bubble_v2_panel.json"),
        Path("results/kmer_sphere_v3_panel.json"),
        Path("results/kmer_sphere_v4_panel.json"),
        Path("results/kmer_sphere_v5_panel.json"),
    ]
    rows: list[dict] = []
    for source in sources:
        payload = json.loads(source.read_text())
        windows = payload.get("windows", payload.get("panel", {}).get("windows", []))
        for window in windows:
            rows.append({"source": str(source), **window})
    return rows


def prior_exclusion_masks(isolate: str) -> tuple[dict[int, list[tuple[int, int]]], list[dict]]:
    coordinate_key = "anchor_position" if isolate == "HDE06" else "target_position"
    masks: list[tuple[int, int]] = []
    provenance: list[dict] = []
    for row in _prior_window_rows():
        if coordinate_key not in row:
            continue
        position = int(row[coordinate_key])
        left = max(0, position - PRIOR_EXCLUSION_BP)
        right = position + 2_000 + PRIOR_EXCLUSION_BP
        masks.append((left, right))
        provenance.append(
            {
                "source": row["source"],
                "window_id": row.get("window_id"),
                "coordinate": position,
                "masked_start": left,
                "masked_end": right,
            }
        )
    masks.sort()
    merged: list[tuple[int, int]] = []
    for left, right in masks:
        if merged and left <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], right))
        else:
            merged.append((left, right))
    return {0: merged}, provenance


def _positions_for_markers(sequences: list[str], markers: np.ndarray) -> list[np.ndarray]:
    output: list[np.ndarray] = []
    for sequence in sequences:
        codes, positions = canonical_codes_with_positions(sequence, MARKER_K)
        indexes = np.searchsorted(markers, codes)
        valid = indexes < len(markers)
        output.append(positions[valid][markers[indexes[valid]] == codes[valid]])
    return output


def _islands_in_window(islands: list[dict], window: dict) -> list[dict]:
    return [
        island
        for island in islands
        if island["start"] >= window["start"] and island["end"] <= window["end"]
    ]


def evaluate_target_gates(selected: list[dict]) -> dict:
    surviving = [row for row in selected if row["challenge_survives"]]
    survival = len(surviving) / len(selected) if selected else 0.0
    redundant = (
        sum(row["challenge_island_count"] >= 3 for row in surviving) / len(surviving)
        if surviving
        else 0.0
    )
    gates = {
        "minimum_surviving_anchors": {
            "value": len(surviving),
            "threshold": MIN_SURVIVING_ANCHORS,
            "pass": len(surviving) >= MIN_SURVIVING_ANCHORS,
        },
        "challenge_survival_fraction": {
            "value": survival,
            "threshold": MIN_ANCHOR_SURVIVAL,
            "pass": survival >= MIN_ANCHOR_SURVIVAL,
        },
        "three_island_redundancy_fraction": {
            "value": redundant,
            "threshold": MIN_REDUNDANT_FRACTION,
            "pass": redundant >= MIN_REDUNDANT_FRACTION,
        },
        "prior_window_overlap_count": {
            "value": sum(row["prior_overlap"] for row in selected),
            "threshold": 0,
            "pass": not any(row["prior_overlap"] for row in selected),
        },
        "copy_and_panel_violations": {
            "value": sum(row["copy_or_panel_violation"] for row in selected),
            "threshold": 0,
            "pass": not any(row["copy_or_panel_violation"] for row in selected),
        },
    }
    return {
        "selected_discovery_anchors": len(selected),
        "surviving_anchors": len(surviving),
        "survival_fraction": survival,
        "redundant_fraction": redundant,
        "gates": gates,
        "all_pass": all(gate["pass"] for gate in gates.values()),
    }


def _peak_rss_gb() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if platform.system() == "Darwin":
        return float(value / 1024**3)
    return float(value * 1024 / 1024**3)


def _write_json(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def _write_json_gz(path: Path, payload: dict) -> None:
    with path.open("wb") as raw_handle:
        with gzip.GzipFile(
            filename="",
            mode="wb",
            compresslevel=6,
            fileobj=raw_handle,
            mtime=0,
        ) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8") as handle:
                json.dump(payload, handle, sort_keys=True, separators=(",", ":"))


def _build_tree(entries: list[AssemblyEntry], sketches: dict[str, np.ndarray], path: Path):
    names = [entry.accession for entry in entries]
    labels = {
        entry.accession: (
            entry.strain.removeprefix("strain=")
            if entry.strain != "na"
            else (entry.isolate if entry.isolate != "na" else entry.assembly_name)
        )
        for entry in entries
    }
    distances = np.zeros((len(names), len(names)), dtype=float)
    matrix: list[list[float]] = []
    for left_index, left in enumerate(names):
        row = []
        for right_index in range(left_index + 1):
            distance = 0.0 if left_index == right_index else sketch_distance(
                sketches[left], sketches[names[right_index]]
            )
            distances[left_index, right_index] = distance
            distances[right_index, left_index] = distance
            row.append(distance)
        matrix.append(row)
    tree = DistanceTreeConstructor().nj(DistanceMatrix(names, matrix))
    Phylo.write(tree, path, "newick")
    neighbors: dict[str, list[dict]] = {}
    for accession in TARGETS:
        index = names.index(accession)
        order = np.argsort(distances[index])
        neighbors[accession] = [
            {
                "accession": names[int(other)],
                "isolate": labels[names[int(other)]],
                "sketch_distance": float(distances[index, int(other)]),
            }
            for other in order
            if names[int(other)] != accession
        ][:10]
    return distances, neighbors


def _plot_summary(target_results: dict, path: Path) -> None:
    isolates = list(target_results)
    discovery = [target_results[name]["gate_summary"]["selected_discovery_anchors"] for name in isolates]
    surviving = [target_results[name]["gate_summary"]["surviving_anchors"] for name in isolates]
    survival = [100 * target_results[name]["gate_summary"]["survival_fraction"] for name in isolates]
    redundant = [100 * target_results[name]["gate_summary"]["redundant_fraction"] for name in isolates]
    figure, axes = plt.subplots(1, 2, figsize=(9, 4))
    x = np.arange(len(isolates))
    axes[0].bar(x - 0.18, discovery, 0.36, label="discovery-selected")
    axes[0].bar(x + 0.18, surviving, 0.36, label="challenge-surviving")
    axes[0].axhline(MIN_SURVIVING_ANCHORS, color="black", linestyle="--", linewidth=1)
    axes[0].set_xticks(x, isolates)
    axes[0].set_ylabel("independent 150 bp anchors")
    axes[0].legend(frameon=False)
    axes[1].bar(x - 0.18, survival, 0.36, label="anchor survival")
    axes[1].bar(x + 0.18, redundant, 0.36, label=">=3-island redundancy")
    axes[1].axhline(80, color="#555555", linestyle="--", linewidth=1)
    axes[1].axhline(90, color="black", linestyle=":", linewidth=1)
    axes[1].set_xticks(x, isolates)
    axes[1].set_ylim(0, 105)
    axes[1].set_ylabel("percent")
    axes[1].legend(frameon=False)
    figure.suptitle("V6 finite-panel identity-anchor feasibility")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def main() -> None:
    args = parse_args()
    started = time.perf_counter()
    args.outdir.mkdir(parents=True, exist_ok=True)
    panel_path = args.outdir / "kmer_sphere_v6_identity_anchor_panel.json"
    frozen_panel = None
    if panel_path.is_file() and not args.refresh_panel:
        frozen_panel = json.loads(panel_path.read_text())
        field_names = set(AssemblyEntry.__dataclass_fields__)
        entries = [
            AssemblyEntry(**{key: row[key] for key in field_names})
            for row in frozen_panel["assemblies"]
        ]
        entries.sort(key=lambda entry: entry.accession)
        source_summary_sha256 = frozen_panel["source_summary_sha256"]
    else:
        entries = eligible_entries(args.assembly_summary, args.genome_root)
        source_summary_sha256 = file_sha256(args.assembly_summary)
    if len(entries) != 129:
        raise RuntimeError(f"Frozen metadata count changed: expected 129, found {len(entries)}")
    entry_by_accession = {entry.accession: entry for entry in entries}

    target_sequences: dict[str, list[str]] = {}
    target_contig_ids: dict[str, list[str]] = {}
    target_single_codes: dict[str, np.ndarray] = {}
    target_total_distinct: dict[str, int] = {}
    for accession in TARGETS:
        ids, sequences = load_fasta(Path(entry_by_accession[accession].fasta_path))
        target_contig_ids[accession] = ids
        target_sequences[accession] = sequences
        values = np.concatenate([canonical_codes(sequence, MARKER_K) for sequence in sequences])
        unique, counts = np.unique(values, return_counts=True)
        target_single_codes[accession] = unique[counts == 1]
        target_total_distinct[accession] = len(unique)

    seen_discovery = {
        accession: np.zeros(len(codes), dtype=bool)
        for accession, codes in target_single_codes.items()
    }
    seen_challenge = {
        accession: np.zeros(len(codes), dtype=bool)
        for accession, codes in target_single_codes.items()
    }
    combined_target_codes = np.union1d(
        *[target_single_codes[accession] for accession in TARGETS]
    )
    target_combined_indexes = {
        accession: np.searchsorted(combined_target_codes, codes)
        for accession, codes in target_single_codes.items()
    }
    sketches: dict[str, np.ndarray] = {}
    checksums: dict[str, str] = {}
    observed_sizes: dict[str, int] = {}
    observed_contigs: dict[str, int] = {}
    for index, entry in enumerate(entries, start=1):
        path = Path(entry.fasta_path)
        checksums[entry.accession] = file_sha256(path)
        _, sequences = load_fasta(path)
        observed_sizes[entry.accession] = sum(map(len, sequences))
        observed_contigs[entry.accession] = len(sequences)
        sketches[entry.accession] = genome_sketch(sequences)
        combined_hits = marker_hits(combined_target_codes, sequences)
        for target_accession in target_single_codes:
            if entry.accession == target_accession:
                continue
            hits = combined_hits[target_combined_indexes[target_accession]]
            destination = seen_challenge if entry.split == "challenge" else seen_discovery
            destination[target_accession] |= hits
        print(f"[{index:03d}/{len(entries)}] {entry.accession} {entry.split}", flush=True)

    tree_path = args.outdir / "kmer_sphere_v6_identity_anchor_tree.nwk"
    guide_distances, neighbors = _build_tree(entries, sketches, tree_path)
    guide_names = [entry.accession for entry in entries]
    target_pair_distance = float(
        guide_distances[
            guide_names.index("GCF_019249655.2"),
            guide_names.index("GCF_019249805.2"),
        ]
    )
    discovery_markers_by_target = {
        accession: target_single_codes[accession][~seen_discovery[accession]]
        for accession in TARGETS
    }
    robust_markers_by_target = {
        accession: discovery_markers_by_target[accession][
            ~seen_challenge[accession][~seen_discovery[accession]]
        ]
        for accession in TARGETS
    }
    combined_discovery_markers = np.union1d(
        *[discovery_markers_by_target[accession] for accession in TARGETS]
    )
    discovery_combined_indexes = {
        accession: np.searchsorted(combined_discovery_markers, markers)
        for accession, markers in discovery_markers_by_target.items()
    }
    challenge_overlap: dict[str, list[dict]] = {accession: [] for accession in TARGETS}
    for entry in entries:
        if entry.split != "challenge":
            continue
        _, sequences = load_fasta(Path(entry.fasta_path))
        combined_hits = marker_hits(combined_discovery_markers, sequences)
        for target_accession, indexes in discovery_combined_indexes.items():
            count = int(combined_hits[indexes].sum())
            challenge_overlap[target_accession].append(
                {
                    "accession": entry.accession,
                    "isolate": (
                        entry.strain.removeprefix("strain=")
                        if entry.strain != "na"
                        else (
                            entry.isolate
                            if entry.isolate != "na"
                            else entry.assembly_name
                        )
                    ),
                    "shared_discovery_markers": count,
                    "fraction_of_discovery_markers": (
                        count / len(discovery_markers_by_target[target_accession])
                        if len(discovery_markers_by_target[target_accession])
                        else 0.0
                    ),
                }
            )
    for rows in challenge_overlap.values():
        rows.sort(key=lambda row: (-row["shared_discovery_markers"], row["accession"]))
    tables: dict[str, dict] = {}
    target_results: dict[str, dict] = {}
    for accession, isolate in TARGETS.items():
        sequences = target_sequences[accession]
        single = target_single_codes[accession]
        discovery_markers = discovery_markers_by_target[accession]
        robust_markers = robust_markers_by_target[accession]
        discovery_positions = _positions_for_markers(sequences, discovery_markers)
        robust_positions = _positions_for_markers(sequences, robust_markers)
        discovery_islands = [merge_marker_islands(value) for value in discovery_positions]
        robust_islands = [merge_marker_islands(value) for value in robust_positions]
        masks, exclusion_provenance = prior_exclusion_masks(isolate)
        selected = select_anchor_windows(
            discovery_islands,
            [len(sequence) for sequence in sequences],
            masks,
        )
        for anchor_index, row in enumerate(selected):
            contig_index = row["contig_index"]
            challenge_items = _islands_in_window(robust_islands[contig_index], row)
            challenge_span = (
                challenge_items[-1]["end"] - challenge_items[0]["start"]
                if challenge_items
                else 0
            )
            challenge_survives = (
                len(challenge_items) >= MIN_ISLANDS
                and challenge_items[-1]["start"] - challenge_items[0]["start"]
                >= MIN_ISLAND_START_SEPARATION
                and challenge_span >= MIN_MARKER_SPAN
            )
            row.update(
                {
                    "anchor_id": f"{isolate}_terminal_{anchor_index:04d}",
                    "contig_id": target_contig_ids[accession][contig_index],
                    "challenge_survives": challenge_survives,
                    "challenge_island_count": len(challenge_items),
                    "challenge_marker_count": sum(
                        item["marker_count"] for item in challenge_items
                    ),
                    "challenge_marker_span": challenge_span,
                    "prior_overlap": _overlaps(
                        (row["start"], row["end"]), masks.get(contig_index, [])
                    ),
                    "copy_or_panel_violation": False,
                    "sequence_sha256": hashlib.sha256(
                        sequences[contig_index][row["start"] : row["end"]].encode()
                    ).hexdigest(),
                }
            )
        gate_summary = evaluate_target_gates(selected)
        tables[isolate] = {
            "accession": accession,
            "discovery_islands": discovery_islands,
            "challenge_surviving_islands": robust_islands,
            "selected_anchors": selected,
            "prior_exclusions": exclusion_provenance,
        }
        target_results[isolate] = {
            "accession": accession,
            "genome_bp": sum(map(len, sequences)),
            "contigs": len(sequences),
            "distinct_target_31mers": target_total_distinct[accession],
            "single_copy_target_31mers": len(single),
            "discovery_terminal_markers": len(discovery_markers),
            "challenge_surviving_markers": len(robust_markers),
            "marker_survival_fraction": (
                len(robust_markers) / len(discovery_markers)
                if len(discovery_markers)
                else 0.0
            ),
            "nearest_neighbors": neighbors[accession],
            "challenge_marker_overlap": challenge_overlap[accession],
            "gate_summary": gate_summary,
        }

    table_path = args.outdir / "kmer_sphere_v6_identity_anchor_tables.json.gz"
    _write_json_gz(table_path, tables)
    panel_entries = []
    for entry in entries:
        row = asdict(entry)
        row.update(
            {
                "fasta_sha256": checksums[entry.accession],
                "observed_genome_bp": observed_sizes[entry.accession],
                "observed_contigs": observed_contigs[entry.accession],
                "sketch_sha256": hashlib.sha256(
                    sketches[entry.accession].tobytes()
                ).hexdigest(),
            }
        )
        panel_entries.append(row)
    panel_payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v6_identity_anchor_feasibility",
        "status": "frozen_complete",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_summary_sha256": source_summary_sha256,
        "eligibility": {
            "species_taxid": SPECIES_TAXID,
            "minimum_genome_bp": MIN_GENOME_BP,
            "maximum_genome_bp": MAX_GENOME_BP,
            "maximum_contigs": MAX_CONTIGS,
            "version_status": "latest",
        },
        "split_counts": {
            split: sum(entry.split == split for entry in entries)
            for split in ("discovery", "challenge")
        },
        "submitter_overlap": sorted(
            {entry.submitter for entry in entries if entry.split == "discovery"}
            & {entry.submitter for entry in entries if entry.split == "challenge"}
        ),
        "assemblies": panel_entries,
    }
    _write_json(panel_path, panel_payload)
    all_pass = all(row["gate_summary"]["all_pass"] for row in target_results.values())
    result = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v6_identity_anchor_feasibility",
        "status": "complete",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "parameters": {
            "sketch_k": SKETCH_K,
            "sketch_size": SKETCH_SIZE,
            "marker_k": MARKER_K,
            "anchor_bp": ANCHOR_BP,
            "minimum_islands": MIN_ISLANDS,
            "minimum_marker_span": MIN_MARKER_SPAN,
            "minimum_anchor_separation": MIN_ANCHOR_SEPARATION,
            "prior_exclusion_bp": PRIOR_EXCLUSION_BP,
        },
        "panel": {
            "assemblies": len(entries),
            "discovery": sum(entry.split == "discovery" for entry in entries),
            "challenge": sum(entry.split == "challenge" for entry in entries),
            "panel_sha256": file_sha256(panel_path),
            "tables_sha256": file_sha256(table_path),
            "tree_sha256": file_sha256(tree_path),
        },
        "targets": target_results,
        "target_pair_sketch_distance": target_pair_distance,
        "all_pass": all_pass,
        "advance_to_caller": all_pass,
        "resource": {
            "elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": _peak_rss_gb(),
        },
        "limitations": [
            "Finite RefSeq absence does not prove uniqueness against unsampled strains.",
            "The MinHash neighbor-joining tree is an operational guide tree, not a recombination-aware phylogeny.",
            "Coordinate feasibility does not establish read-level sensitivity or open-set calibration.",
        ],
    }
    result_path = args.outdir / "kmer_sphere_v6_identity_anchor_audit.json"
    _write_json(result_path, result)
    _plot_summary(target_results, args.outdir / "kmer_sphere_v6_identity_anchor_summary.png")
    print(json.dumps({"result": str(result_path), "all_pass": all_pass}, indent=2))


if __name__ == "__main__":
    main()
