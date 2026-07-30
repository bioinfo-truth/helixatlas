#!/usr/bin/env python3
"""Minimal whole-genome benchmark on natural Segatella copri isolates."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import time
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import umap
from Bio import SeqIO
from sklearn.neighbors import NearestNeighbors

from pilot import (
    BASE_TO_BITS,
    ReadRecord,
    introduce_substitution_errors,
    project_sketch,
    quantile_dict,
    reverse_complement,
)
from vectorizers import VectorizerSpec, build_specs, vectorize_reads


SEED = 20260730
READ_LENGTH = 150
FRAGMENT_MEAN = 350
FRAGMENT_SD = 30
ERROR_RATE = 0.002
PROJECTION_DIMENSION = 128
KNN_NEIGHBORS = 10
ANCHOR_KMER = 31
ANCHOR_STRIDE = 97
ANCHOR_LOCI = 400
TILE_RADIUS = 25
TILE_STEP = 5
BALANCED_PAIRS_PER_ISOLATE = 750
MIXTURE_PAIRS = 2_500
ABUNDANCE_FRACTIONS = (0.5, 0.1, 0.01)
REPLICATES = 3
VECTORIZER_NAMES = ("single_k15", "k15_plus_order16_lite")


@dataclass(frozen=True)
class PanelEntry:
    accession: str
    isolate: str
    role: str
    assembly_level: str
    assembly_name: str
    expected_length: int
    expected_sha256: str
    path: Path


@dataclass(frozen=True)
class Assembly:
    entry: PanelEntry
    contig_ids: tuple[str, ...]
    contigs: tuple[str, ...]
    sha256: str

    @property
    def total_length(self) -> int:
        return sum(map(len, self.contigs))

    @property
    def longest_contig(self) -> str:
        return max(self.contigs, key=len)


@dataclass(frozen=True)
class AnchorMatch:
    code: int
    anchor_position: int
    anchor_forward: bool
    target_position: int
    target_forward: bool


@dataclass
class AnchorTiles:
    reads: list[ReadRecord]
    labels: np.ndarray
    locus_ids: np.ndarray
    offsets: np.ndarray
    center_anchor_indices: np.ndarray
    center_target_indices: np.ndarray
    center_equal: np.ndarray


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/whole_genome_panel.tsv"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--anchor-loci", type=int, default=ANCHOR_LOCI)
    parser.add_argument(
        "--balanced-pairs-per-isolate",
        type=int,
        default=BALANCED_PAIRS_PER_ISOLATE,
    )
    parser.add_argument(
        "--mixture-pairs",
        type=int,
        default=MIXTURE_PAIRS,
    )
    parser.add_argument("--replicates", type=int, default=REPLICATES)
    return parser.parse_args()


def read_manifest(path: Path, root: Path) -> list[PanelEntry]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    entries = [
        PanelEntry(
            accession=row["accession"],
            isolate=row["isolate"],
            role=row["role"],
            assembly_level=row["assembly_level"],
            assembly_name=row["assembly_name"],
            expected_length=int(row["length_bp"]),
            expected_sha256=row["sha256"],
            path=root / row["path"],
        )
        for row in rows
    ]
    if len(entries) < 3:
        raise ValueError("Whole-genome panel requires at least three assemblies")
    if sum(entry.role == "anchor" for entry in entries) != 1:
        raise ValueError("Whole-genome panel requires exactly one anchor")
    return entries


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_assembly(entry: PanelEntry) -> Assembly:
    if not entry.path.is_file():
        raise FileNotFoundError(
            f"Missing {entry.accession}: {entry.path}. "
            "Run scripts/download_whole_genome_panel.sh first."
        )
    opener = gzip.open if entry.path.suffix == ".gz" else open
    with opener(entry.path, "rt") as handle:
        records = list(SeqIO.parse(handle, "fasta"))
    if not records:
        raise ValueError(f"No FASTA records in {entry.path}")
    contigs = tuple(str(record.seq).upper() for record in records)
    observed_length = sum(map(len, contigs))
    if observed_length != entry.expected_length:
        raise ValueError(
            f"{entry.accession} length mismatch: "
            f"manifest={entry.expected_length}, observed={observed_length}"
        )
    observed_sha256 = sha256_file(entry.path)
    if observed_sha256 != entry.expected_sha256:
        raise ValueError(
            f"{entry.accession} SHA-256 mismatch: "
            f"manifest={entry.expected_sha256}, observed={observed_sha256}"
        )
    return Assembly(
        entry=entry,
        contig_ids=tuple(record.id for record in records),
        contigs=contigs,
        sha256=observed_sha256,
    )


def iter_oriented_codes(sequence: str, kmer: int):
    mask = (1 << (2 * kmer)) - 1
    forward = 0
    reverse = 0
    valid = 0
    for index, byte in enumerate(sequence.encode("ascii")):
        bits = int(BASE_TO_BITS[byte])
        if bits > 3:
            forward = reverse = valid = 0
            continue
        forward = ((forward << 2) | bits) & mask
        reverse = (reverse >> 2) | ((3 - bits) << (2 * (kmer - 1)))
        valid += 1
        if valid >= kmer:
            yield index - kmer + 1, forward, reverse


def _candidate_counts(
    sequence: str,
    candidates: set[int],
    kmer: int,
) -> tuple[dict[int, int], dict[int, tuple[int, bool]]]:
    counts = {code: 0 for code in candidates}
    first_match: dict[int, tuple[int, bool]] = {}
    for position, forward, reverse in iter_oriented_codes(sequence, kmer):
        code = min(forward, reverse)
        if code not in counts:
            continue
        counts[code] += 1
        if counts[code] == 1:
            first_match[code] = (position, forward <= reverse)
    return counts, first_match


def _window_start(
    kmer_position: int,
    forward: bool,
    offset: int,
    read_length: int,
    kmer: int,
) -> int:
    left_flank = (read_length - kmer) // 2
    right_flank = read_length - kmer - left_flank
    if forward:
        return kmer_position - left_flank + offset
    return kmer_position - right_flank - offset


def oriented_read(
    sequence: str,
    kmer_position: int,
    forward: bool,
    offset: int,
    read_length: int = READ_LENGTH,
    kmer: int = ANCHOR_KMER,
) -> tuple[str, int]:
    start = _window_start(
        kmer_position,
        forward,
        offset,
        read_length,
        kmer,
    )
    if start < 0 or start + read_length > len(sequence):
        raise ValueError("Oriented read extends beyond contig")
    read = sequence[start : start + read_length]
    return (read if forward else reverse_complement(read)), start


def shared_unique_anchors(
    anchor: str,
    target: str,
    max_loci: int,
    seed: int,
    kmer: int = ANCHOR_KMER,
    stride: int = ANCHOR_STRIDE,
) -> list[AnchorMatch]:
    margin = READ_LENGTH + TILE_RADIUS
    sampled: dict[int, tuple[int, bool] | None] = {}
    for position, forward, reverse in iter_oriented_codes(anchor, kmer):
        if position < margin or position + kmer + margin >= len(anchor):
            continue
        if position % stride:
            continue
        code = min(forward, reverse)
        sampled[code] = (
            None
            if code in sampled
            else (position, forward <= reverse)
        )
    candidates = {
        code: match for code, match in sampled.items() if match is not None
    }
    candidate_codes = set(candidates)
    anchor_counts, _ = _candidate_counts(anchor, candidate_codes, kmer)
    target_counts, target_matches = _candidate_counts(
        target,
        candidate_codes,
        kmer,
    )

    matches: list[AnchorMatch] = []
    for code, anchor_match in candidates.items():
        if anchor_counts[code] != 1 or target_counts[code] != 1:
            continue
        anchor_position, anchor_forward = anchor_match
        target_position, target_forward = target_matches[code]
        try:
            for offset in (-TILE_RADIUS, TILE_RADIUS):
                oriented_read(
                    anchor,
                    anchor_position,
                    anchor_forward,
                    offset,
                    kmer=kmer,
                )
                oriented_read(
                    target,
                    target_position,
                    target_forward,
                    offset,
                    kmer=kmer,
                )
        except ValueError:
            continue
        matches.append(
            AnchorMatch(
                code=code,
                anchor_position=anchor_position,
                anchor_forward=anchor_forward,
                target_position=target_position,
                target_forward=target_forward,
            )
        )

    if len(matches) < max_loci:
        raise ValueError(
            f"Only {len(matches)} shared unique anchors; requested {max_loci}"
        )
    rng = np.random.default_rng(seed)
    selected = rng.choice(len(matches), size=max_loci, replace=False)
    return sorted((matches[int(index)] for index in selected), key=lambda m: m.anchor_position)


def make_anchor_tiles(
    anchor: Assembly,
    target: Assembly,
    matches: list[AnchorMatch],
) -> AnchorTiles:
    anchor_sequence = anchor.longest_contig
    target_sequence = target.longest_contig
    tile_offsets = tuple(
        range(-TILE_RADIUS, TILE_RADIUS + 1, TILE_STEP)
    )
    reads: list[ReadRecord] = []
    labels: list[int] = []
    locus_ids: list[int] = []
    offsets: list[int] = []
    center_anchor_indices: list[int] = []
    center_target_indices: list[int] = []
    center_equal: list[bool] = []

    for locus_id, match in enumerate(matches):
        centers: dict[int, str] = {}
        for label, assembly, position, forward in (
            (
                0,
                anchor,
                match.anchor_position,
                match.anchor_forward,
            ),
            (
                1,
                target,
                match.target_position,
                match.target_forward,
            ),
        ):
            sequence = assembly.longest_contig
            for offset in tile_offsets:
                read_sequence, start = oriented_read(
                    sequence,
                    position,
                    forward,
                    offset,
                )
                index = len(reads)
                reads.append(
                    ReadRecord(
                        name=(
                            f"L{locus_id:04d}_{assembly.entry.isolate}_"
                            f"{offset:+03d}"
                        ),
                        sequence=read_sequence,
                        strain=label,
                        start=start,
                        midpoint=start + READ_LENGTH / 2,
                        mate=1,
                        overlaps_variant=(offset == 0),
                    )
                )
                labels.append(label)
                locus_ids.append(locus_id)
                offsets.append(offset)
                if offset == 0:
                    centers[label] = read_sequence
                    if label == 0:
                        center_anchor_indices.append(index)
                    else:
                        center_target_indices.append(index)
        center_equal.append(centers[0] == centers[1])

    return AnchorTiles(
        reads=reads,
        labels=np.asarray(labels, dtype=np.int8),
        locus_ids=np.asarray(locus_ids, dtype=np.int32),
        offsets=np.asarray(offsets, dtype=np.int16),
        center_anchor_indices=np.asarray(
            center_anchor_indices,
            dtype=np.int32,
        ),
        center_target_indices=np.asarray(
            center_target_indices,
            dtype=np.int32,
        ),
        center_equal=np.asarray(center_equal, dtype=bool),
    )


def knn_diagnostics(
    projected: np.ndarray,
    labels: np.ndarray,
    pair_ids: list[str] | None = None,
    locus_ids: np.ndarray | None = None,
    neighbors: int = KNN_NEIGHBORS,
) -> tuple[dict, np.ndarray]:
    model = NearestNeighbors(
        n_neighbors=neighbors + 1,
        metric="cosine",
        algorithm="brute",
        n_jobs=6,
    )
    model.fit(projected)
    _, indices = model.kneighbors(projected)
    indices = indices[:, 1:]
    purity = (labels[indices] == labels[:, None]).mean(axis=1)
    class_counts = Counter(int(value) for value in labels)
    classes = sorted(class_counts)
    predictions = np.asarray(
        [
            min(
                classes,
                key=lambda label: (
                    -int(np.sum(labels[row] == label)),
                    label,
                ),
            )
            for row in indices
        ],
        dtype=labels.dtype,
    )
    per_class = {}
    recalls = []
    total = len(labels)
    for label in classes:
        mask = labels == label
        fraction = class_counts[label] / total
        class_purity = float(np.mean(purity[mask]))
        recall = float(np.mean(predictions[mask] == label))
        recalls.append(recall)
        per_class[str(label)] = {
            "n_reads": int(np.sum(mask)),
            "fraction": fraction,
            "knn_same_label_fraction": class_purity,
            "adjusted_separation": (
                (class_purity - fraction) / max(1 - fraction, 1e-12)
            ),
            "knn_recall": recall,
        }
    random_baseline = sum((count / total) ** 2 for count in class_counts.values())
    result = {
        "n_reads": total,
        "neighbors": neighbors,
        "random_same_label_baseline": random_baseline,
        "mean_same_label_fraction": float(np.mean(purity)),
        "adjusted_global_separation": (
            (float(np.mean(purity)) - random_baseline)
            / max(1 - random_baseline, 1e-12)
        ),
        "balanced_knn_accuracy": float(np.mean(recalls)),
        "per_class": per_class,
    }
    if pair_ids is not None:
        mate_index = {}
        for index, pair_id in enumerate(pair_ids):
            mate_index.setdefault(pair_id, []).append(index)
        mate_hits = []
        for index, pair_id in enumerate(pair_ids):
            candidates = mate_index[pair_id]
            mate = next((item for item in candidates if item != index), None)
            if mate is not None:
                mate_hits.append(mate in indices[index])
        result["mate_in_top10_fraction"] = float(np.mean(mate_hits))
    if locus_ids is not None:
        result["mean_same_locus_neighbor_fraction"] = float(
            np.mean(locus_ids[indices] == locus_ids[:, None])
        )
    return result, indices


def anchored_metrics(
    tiles: AnchorTiles,
    spec: VectorizerSpec,
    seed: int,
) -> tuple[dict, np.ndarray]:
    started = time.perf_counter()
    sketch = vectorize_reads(tiles.reads, spec)
    vector_seconds = time.perf_counter() - started
    projected = project_sketch(sketch, PROJECTION_DIMENSION, seed)
    knn, neighbor_indices = knn_diagnostics(
        projected,
        tiles.labels,
        locus_ids=tiles.locus_ids,
    )

    left = sketch[tiles.center_anchor_indices]
    right = sketch[tiles.center_target_indices]
    center_distances = 1.0 - np.asarray(
        left.multiply(right).sum(axis=1)
    ).ravel()
    local_left: list[int] = []
    local_right: list[int] = []
    for label in (0, 1):
        for locus_id in range(len(tiles.center_equal)):
            group = np.flatnonzero(
                (tiles.labels == label) & (tiles.locus_ids == locus_id)
            )
            order = group[np.argsort(tiles.offsets[group])]
            local_left.extend(order[:-1])
            local_right.extend(order[1:])
    local_distances = 1.0 - np.asarray(
        sketch[local_left].multiply(sketch[local_right]).sum(axis=1)
    ).ravel()
    divergent = ~tiles.center_equal
    center_indices = np.concatenate(
        [
            tiles.center_anchor_indices[divergent],
            tiles.center_target_indices[divergent],
        ]
    )
    center_purity = (
        tiles.labels[neighbor_indices[center_indices]]
        == tiles.labels[center_indices, None]
    ).mean(axis=1)
    divergent_purity = float(np.mean(center_purity))
    branch_distance = float(np.median(center_distances[divergent]))
    local_distance = float(np.median(local_distances))
    return {
        "n_loci": len(tiles.center_equal),
        "n_reads": len(tiles.reads),
        "identical_center_read_fraction": float(np.mean(tiles.center_equal)),
        "n_divergent_center_reads": int(2 * np.sum(divergent)),
        "center_cross_isolate_distance_all": quantile_dict(center_distances),
        "center_cross_isolate_distance_divergent": quantile_dict(
            center_distances[divergent]
        ),
        "within_isolate_5bp_shift_distance": quantile_dict(local_distances),
        "divergent_branch_to_local_shift_ratio": (
            branch_distance / max(local_distance, 1e-12)
        ),
        "divergent_center_knn_same_isolate_fraction": divergent_purity,
        "divergent_center_adjusted_separation": 2 * (divergent_purity - 0.5),
        "knn": knn,
        "timing": {
            "vectorization_seconds": vector_seconds,
            "reads_per_second": len(tiles.reads) / vector_seconds,
        },
    }, projected


def _choose_fragment(
    assembly: Assembly,
    fragment_length: int,
    rng: np.random.Generator,
) -> tuple[str, int]:
    capacities = np.asarray(
        [max(0, len(contig) - fragment_length + 1) for contig in assembly.contigs],
        dtype=np.float64,
    )
    if capacities.sum() == 0:
        raise ValueError(f"No contig can fit {fragment_length} bp")
    contig_index = int(rng.choice(len(assembly.contigs), p=capacities / capacities.sum()))
    sequence = assembly.contigs[contig_index]
    start = int(rng.integers(0, len(sequence) - fragment_length + 1))
    return sequence, start


def simulate_assembly_pairs(
    assembly: Assembly,
    label: int,
    n_pairs: int,
    rng: np.random.Generator,
    prefix: str,
    error_rate: float = ERROR_RATE,
) -> list[ReadRecord]:
    reads: list[ReadRecord] = []
    for pair_index in range(n_pairs):
        fragment_length = int(round(rng.normal(FRAGMENT_MEAN, FRAGMENT_SD)))
        fragment_length = max(2 * READ_LENGTH, fragment_length)
        sequence, fragment_start = _choose_fragment(
            assembly,
            fragment_length,
            rng,
        )
        r1_start = fragment_start
        r2_start = fragment_start + fragment_length - READ_LENGTH
        r1 = sequence[r1_start : r1_start + READ_LENGTH]
        r2 = reverse_complement(
            sequence[r2_start : r2_start + READ_LENGTH]
        )
        if error_rate:
            r1 = introduce_substitution_errors(r1, error_rate, rng)
            r2 = introduce_substitution_errors(r2, error_rate, rng)
        pair_id = f"{prefix}_{assembly.entry.isolate}_P{pair_index:06d}"
        for mate, start, read in (
            (1, r1_start, r1),
            (2, r2_start, r2),
        ):
            reads.append(
                ReadRecord(
                    name=f"{pair_id}/{mate}",
                    sequence=read,
                    strain=label,
                    start=start,
                    midpoint=start + READ_LENGTH / 2,
                    mate=mate,
                    overlaps_variant=False,
                )
            )
    return reads


def evaluate_read_cloud(
    reads: list[ReadRecord],
    specs: dict[str, VectorizerSpec],
    seed: int,
    keep_embeddings: bool = False,
) -> tuple[dict, dict[str, np.ndarray]]:
    labels = np.asarray([read.strain for read in reads], dtype=np.int8)
    pair_ids = [read.name.rsplit("/", 1)[0] for read in reads]
    results = {}
    embeddings = {}
    for name, spec in specs.items():
        started = time.perf_counter()
        sketch = vectorize_reads(reads, spec)
        vector_seconds = time.perf_counter() - started
        projected = project_sketch(sketch, PROJECTION_DIMENSION, seed)
        metrics, _ = knn_diagnostics(
            projected,
            labels,
            pair_ids=pair_ids,
        )
        metrics["timing"] = {
            "vectorization_seconds": vector_seconds,
            "reads_per_second": len(reads) / vector_seconds,
        }
        results[name] = metrics
        if keep_embeddings:
            reducer = umap.UMAP(
                n_components=2,
                n_neighbors=20,
                min_dist=0.05,
                metric="cosine",
                random_state=seed,
                n_jobs=1,
            )
            embeddings[name] = reducer.fit_transform(projected)
    return results, embeddings


def summarize_runs(runs: list[dict]) -> dict:
    grouped: dict[tuple[str, str, float], list[dict]] = {}
    for run in runs:
        for vectorizer, metrics in run["vectorizers"].items():
            key = (run["target"], vectorizer, run["target_fraction"])
            grouped.setdefault(key, []).append(metrics)
    summary = {}
    for (target, vectorizer, fraction), metrics_list in grouped.items():
        values = np.asarray(
            [
                item["per_class"]["1"]["adjusted_separation"]
                for item in metrics_list
            ]
        )
        recall = np.asarray(
            [item["per_class"]["1"]["knn_recall"] for item in metrics_list]
        )
        target_payload = summary.setdefault(target, {}).setdefault(
            vectorizer,
            {},
        )
        target_payload[f"{fraction:g}"] = {
            "replicates": len(metrics_list),
            "target_adjusted_separation_mean": float(np.mean(values)),
            "target_adjusted_separation_sd": float(
                np.std(values, ddof=1) if len(values) > 1 else 0
            ),
            "target_adjusted_separation_min": float(np.min(values)),
            "target_adjusted_separation_max": float(np.max(values)),
            "target_knn_recall_mean": float(np.mean(recall)),
            "target_knn_recall_sd": float(
                np.std(recall, ddof=1) if len(recall) > 1 else 0
            ),
        }
    return summary


def plot_balanced_umap(
    outpath: Path,
    embeddings: dict[str, np.ndarray],
    labels: np.ndarray,
    assemblies: list[Assembly],
) -> None:
    palette = np.asarray(["#2563EB", "#DC2626", "#16A34A"])
    fig, axes = plt.subplots(
        1,
        len(embeddings),
        figsize=(7 * len(embeddings), 5.5),
        constrained_layout=True,
    )
    axes = np.atleast_1d(axes)
    for axis, (name, embedding) in zip(axes, embeddings.items(), strict=True):
        for label, assembly in enumerate(assemblies):
            mask = labels == label
            axis.scatter(
                embedding[mask, 0],
                embedding[mask, 1],
                s=6,
                alpha=0.35,
                linewidths=0,
                color=palette[label],
                label=assembly.entry.isolate,
            )
        axis.set_title(name)
        axis.set_xlabel("UMAP-1")
        axis.set_ylabel("UMAP-2")
        axis.legend(frameon=False)
    fig.suptitle(
        "Balanced natural-isolate read cloud (labels used only for coloring)",
        fontsize=14,
    )
    fig.savefig(outpath, dpi=220)
    plt.close(fig)


def plot_summary(outpath: Path, payload: dict) -> None:
    specs = list(payload["design"]["vectorizers"])
    targets = list(payload["anchored_pairs"])
    colors = {
        "single_k15": "#64748B",
        "k15_plus_order16_lite": "#0EA5E9",
    }
    x = np.arange(len(targets))
    width = 0.36
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)

    for index, spec in enumerate(specs):
        values = [
            payload["anchored_pairs"][target]["vectorizers"][spec][
                "divergent_branch_to_local_shift_ratio"
            ]
            for target in targets
        ]
        axes[0, 0].bar(
            x + (index - 0.5) * width,
            values,
            width,
            color=colors[spec],
            label=spec,
        )
    axes[0, 0].set_xticks(x, targets)
    axes[0, 0].set_ylabel("distance ratio")
    axes[0, 0].set_title("Natural divergent branch / 5-bp local shift")
    axes[0, 0].legend(frameon=False)

    for index, spec in enumerate(specs):
        values = [
            payload["anchored_pairs"][target]["vectorizers"][spec][
                "divergent_center_adjusted_separation"
            ]
            for target in targets
        ]
        axes[0, 1].bar(
            x + (index - 0.5) * width,
            values,
            width,
            color=colors[spec],
        )
    axes[0, 1].set_xticks(x, targets)
    axes[0, 1].axhline(0, color="#475569", linewidth=1)
    axes[0, 1].set_ylim(-1, 1)
    axes[0, 1].set_ylabel("adjusted separation")
    axes[0, 1].set_title("Anchored divergent-read local separation")

    balanced = payload["balanced_panel"]["vectorizers"]
    axes[1, 0].bar(
        specs,
        [balanced[spec]["adjusted_global_separation"] for spec in specs],
        color=[colors[spec] for spec in specs],
    )
    axes[1, 0].axhline(0, color="#475569", linewidth=1)
    axes[1, 0].set_ylim(-0.05, 0.05)
    axes[1, 0].set_ylabel("adjusted separation")
    axes[1, 0].set_title("Genome-wide balanced three-isolate cloud")
    axes[1, 0].tick_params(axis="x", rotation=10)

    fractions = np.asarray(ABUNDANCE_FRACTIONS)
    markers = {"HDE06": "o", "HDE04": "s"}
    for target in targets:
        for spec in specs:
            series = payload["abundance_summary"][target][spec]
            means = np.asarray(
                [
                    series[f"{fraction:g}"][
                        "target_adjusted_separation_mean"
                    ]
                    for fraction in fractions
                ]
            )
            standard_deviations = np.asarray(
                [
                    series[f"{fraction:g}"][
                        "target_adjusted_separation_sd"
                    ]
                    for fraction in fractions
                ]
            )
            axes[1, 1].errorbar(
                fractions,
                means,
                yerr=standard_deviations,
                marker=markers.get(target, "o"),
                color=colors[spec],
                linestyle="-" if target == targets[0] else "--",
                capsize=3,
                label=f"{target}, {spec}",
            )
    axes[1, 1].set_xscale("log")
    axes[1, 1].invert_xaxis()
    axes[1, 1].set_xticks(fractions, labels=["50%", "10%", "1%"])
    axes[1, 1].axhline(0, color="#475569", linewidth=1)
    axes[1, 1].set_xlabel("target read fraction")
    axes[1, 1].set_ylabel("adjusted target separation (mean ± SD)")
    axes[1, 1].set_title("Low-abundance natural-isolate separation")
    axes[1, 1].legend(frameon=False, fontsize=7)

    fig.suptitle("HelixAtlas minimal whole-genome benchmark", fontsize=15)
    fig.savefig(outpath, dpi=220)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    root = Path(__file__).resolve().parent
    manifest = args.manifest if args.manifest.is_absolute() else root / args.manifest
    outdir = args.outdir if args.outdir.is_absolute() else root / args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()

    entries = read_manifest(manifest, root)
    assemblies = [load_assembly(entry) for entry in entries]
    anchor = next(item for item in assemblies if item.entry.role == "anchor")
    targets = [item for item in assemblies if item.entry.role == "target"]
    specs = {
        spec.name: spec
        for spec in build_specs()
        if spec.name in VECTORIZER_NAMES
    }
    if set(specs) != set(VECTORIZER_NAMES):
        raise ValueError("Requested vectorizer specification is missing")

    payload = {
        "design": {
            "seed": args.seed,
            "read_length_bp": READ_LENGTH,
            "fragment_mean_bp": FRAGMENT_MEAN,
            "fragment_sd_bp": FRAGMENT_SD,
            "substitution_error_rate": ERROR_RATE,
            "projection_dimension": PROJECTION_DIMENSION,
            "knn_neighbors": KNN_NEIGHBORS,
            "vectorizers": list(specs),
            "anchor_kmer": ANCHOR_KMER,
            "anchor_stride_bp": ANCHOR_STRIDE,
            "anchor_loci_per_pair": args.anchor_loci,
            "tile_offsets_bp": list(
                range(-TILE_RADIUS, TILE_RADIUS + 1, TILE_STEP)
            ),
            "balanced_pairs_per_isolate": args.balanced_pairs_per_isolate,
            "mixture_pairs": args.mixture_pairs,
            "abundance_fractions": list(ABUNDANCE_FRACTIONS),
            "replicates": args.replicates,
            "note": (
                "Genome accessions, isolate labels, exact shared anchors, and "
                "coordinates are used only for sampling and evaluation. "
                "Vectorization consumes one read sequence at a time."
            ),
        },
        "assemblies": [
            {
                "accession": assembly.entry.accession,
                "isolate": assembly.entry.isolate,
                "role": assembly.entry.role,
                "assembly_level": assembly.entry.assembly_level,
                "assembly_name": assembly.entry.assembly_name,
                "path": str(assembly.entry.path.relative_to(root)),
                "sha256": assembly.sha256,
                "n_contigs": len(assembly.contigs),
                "total_length_bp": assembly.total_length,
                "longest_contig_bp": len(assembly.longest_contig),
            }
            for assembly in assemblies
        ],
        "anchored_pairs": {},
    }

    for target_index, target in enumerate(targets):
        matches = shared_unique_anchors(
            anchor.longest_contig,
            target.longest_contig,
            args.anchor_loci,
            args.seed + target_index,
        )
        tiles = make_anchor_tiles(anchor, target, matches)
        pair_payload = {
            "anchor": anchor.entry.isolate,
            "target": target.entry.isolate,
            "n_shared_unique_31mer_loci": len(matches),
            "anchor_position_span_bp": [
                min(match.anchor_position for match in matches),
                max(match.anchor_position for match in matches),
            ],
            "vectorizers": {},
        }
        for spec_index, (name, spec) in enumerate(specs.items()):
            metrics, _ = anchored_metrics(
                tiles,
                spec,
                args.seed + target_index * 10 + spec_index,
            )
            pair_payload["vectorizers"][name] = metrics
        payload["anchored_pairs"][target.entry.isolate] = pair_payload

    balanced_rng = np.random.default_rng(args.seed + 100)
    balanced_reads: list[ReadRecord] = []
    for label, assembly in enumerate(assemblies):
        balanced_reads.extend(
            simulate_assembly_pairs(
                assembly,
                label,
                args.balanced_pairs_per_isolate,
                balanced_rng,
                "balanced",
            )
        )
    balanced_rng.shuffle(balanced_reads)
    balanced_results, balanced_embeddings = evaluate_read_cloud(
        balanced_reads,
        specs,
        args.seed + 100,
        keep_embeddings=True,
    )
    balanced_labels = np.asarray(
        [read.strain for read in balanced_reads],
        dtype=np.int8,
    )
    payload["balanced_panel"] = {
        "n_reads": len(balanced_reads),
        "class_labels": {
            str(index): assembly.entry.isolate
            for index, assembly in enumerate(assemblies)
        },
        "vectorizers": balanced_results,
    }
    plot_balanced_umap(
        outdir / "whole_genome_umap.png",
        balanced_embeddings,
        balanced_labels,
        assemblies,
    )

    abundance_runs = []
    for target_index, target in enumerate(targets):
        for fraction_index, target_fraction in enumerate(ABUNDANCE_FRACTIONS):
            for replicate in range(args.replicates):
                run_seed = (
                    args.seed
                    + 1_000
                    + target_index * 100
                    + fraction_index * 10
                    + replicate
                )
                rng = np.random.default_rng(run_seed)
                target_pairs = round(args.mixture_pairs * target_fraction)
                anchor_pairs = args.mixture_pairs - target_pairs
                reads = simulate_assembly_pairs(
                    anchor,
                    0,
                    anchor_pairs,
                    rng,
                    f"mix_{target.entry.isolate}_{target_fraction:g}_r{replicate}",
                )
                reads.extend(
                    simulate_assembly_pairs(
                        target,
                        1,
                        target_pairs,
                        rng,
                        f"mix_{target.entry.isolate}_{target_fraction:g}_r{replicate}",
                    )
                )
                rng.shuffle(reads)
                vectorizer_results, _ = evaluate_read_cloud(
                    reads,
                    specs,
                    run_seed,
                )
                abundance_runs.append(
                    {
                        "target": target.entry.isolate,
                        "target_fraction": target_fraction,
                        "replicate": replicate,
                        "seed": run_seed,
                        "n_reads": len(reads),
                        "vectorizers": vectorizer_results,
                    }
                )
    payload["abundance_runs"] = abundance_runs
    payload["abundance_summary"] = summarize_runs(abundance_runs)
    payload["elapsed_seconds"] = time.perf_counter() - started
    plot_summary(outdir / "whole_genome_metrics.png", payload)

    with (outdir / "whole_genome_benchmark.json").open("w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
