#!/usr/bin/env python3
"""Quickly test the fixed k-mer shift-sphere hypothesis."""

from __future__ import annotations

import argparse
import json
import math
import time
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np

from pilot import (
    ReadRecord,
    introduce_substitution_errors,
    reverse_complement,
    simulate_mixture,
)
from unitig_bubble_validation import BubbleConfig, best_graph_bubble
from whole_genome_benchmark import (
    Assembly,
    load_assembly,
    make_anchor_tiles,
    read_manifest,
    shared_unique_anchors,
    simulate_assembly_pairs,
)


SEED = 20260803
MAIN_K = 21
SENSITIVITY_K = 15
READ_LENGTH = 150
LOCAL_ANCHORS = 50
GLOBAL_PAIRS_PER_ISOLATE = 250
COVERAGE_INTERVAL_BP = 20_000
COVERAGES = (0.1, 0.5, 1, 2, 5, 10)
ERROR_RATES = (0.0, 0.002)
COVERAGE_REPLICATES = 3
BASES = "ACGT"
BASE_TO_INT = {base: index for index, base in enumerate(BASES)}


@dataclass
class ObservedSphere:
    graph: nx.DiGraph
    paths: list[tuple[int, ...]]
    edge_counts: Counter[tuple[int, int]]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/whole_genome_panel.tsv"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument(
        "--global-pairs-per-isolate",
        type=int,
        default=GLOBAL_PAIRS_PER_ISOLATE,
    )
    return parser.parse_args()


def encode_kmer(word: str) -> int:
    code = 0
    for base in word:
        if base not in BASE_TO_INT:
            raise ValueError(f"Invalid DNA base {base!r}")
        code = (code << 2) | BASE_TO_INT[base]
    return code


def decode_kmer(code: int, kmer: int) -> str:
    letters = ["A"] * kmer
    for index in range(kmer - 1, -1, -1):
        letters[index] = BASES[code & 3]
        code >>= 2
    return "".join(letters)


def shift_code(code: int, base: str | int, kmer: int) -> int:
    bits = BASE_TO_INT[base] if isinstance(base, str) else int(base)
    if bits < 0 or bits > 3:
        raise ValueError("Base code must be in [0, 3]")
    suffix_mask = (1 << (2 * (kmer - 1))) - 1
    return ((code & suffix_mask) << 2) | bits


def iter_sequence_codes(sequence: str, kmer: int):
    mask = (1 << (2 * kmer)) - 1
    code = 0
    valid = 0
    for index, base in enumerate(sequence):
        bits = BASE_TO_INT.get(base)
        if bits is None:
            code = 0
            valid = 0
            continue
        code = ((code << 2) | bits) & mask
        valid += 1
        if valid >= kmer:
            yield index - kmer + 1, code


def sequence_path(sequence: str, kmer: int) -> tuple[int, ...]:
    return tuple(code for _, code in iter_sequence_codes(sequence, kmer))


def universal_sphere(kmer: int) -> nx.DiGraph:
    graph = nx.DiGraph()
    for code in range(1 << (2 * kmer)):
        for base in range(4):
            graph.add_edge(code, shift_code(code, base, kmer))
    return graph


def toy_sphere_diagnostics(kmer: int = 4) -> dict:
    graph = universal_sphere(kmer)
    in_degrees = [degree for _, degree in graph.in_degree()]
    out_degrees = [degree for _, degree in graph.out_degree()]
    return {
        "kmer": kmer,
        "nodes": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        "expected_nodes": 4**kmer,
        "expected_edges": 4 ** (kmer + 1),
        "min_in_degree": min(in_degrees),
        "max_in_degree": max(in_degrees),
        "min_out_degree": min(out_degrees),
        "max_out_degree": max(out_degrees),
        "strongly_connected": nx.is_strongly_connected(graph),
        "directed_diameter": nx.diameter(graph),
    }


def genome_walk_diagnostics(sequence: str, kmer: int) -> dict:
    previous: int | None = None
    positions = 0
    transitions = 0
    violations = 0
    segments = 0
    previous_position: int | None = None
    for position, code in iter_sequence_codes(sequence, kmer):
        positions += 1
        if previous_position is None or position != previous_position + 1:
            segments += 1
        else:
            transitions += 1
            if shift_code(previous, code & 3, kmer) != code:
                violations += 1
        previous = code
        previous_position = position
    return {
        "kmer": kmer,
        "sequence_length_bp": len(sequence),
        "walk_nodes": positions,
        "walk_transitions": transitions,
        "valid_segments": segments,
        "shift_violations": violations,
        "valid_transition_fraction": (
            1 - violations / transitions if transitions else math.nan
        ),
    }


def canonical_read_path(read: ReadRecord, kmer: int) -> tuple[int, ...]:
    reverse = reverse_complement(read.sequence)
    oriented = min(read.sequence, reverse)
    return sequence_path(oriented, kmer)


def build_observed_sphere(
    reads: list[ReadRecord],
    kmer: int,
    min_edge_count: int = 1,
) -> ObservedSphere:
    paths = [canonical_read_path(read, kmer) for read in reads]
    counts: Counter[tuple[int, int]] = Counter()
    fragments: dict[tuple[int, int], set[str]] = defaultdict(set)
    for read, path in zip(reads, paths, strict=True):
        fragment = read.name.rsplit("/", 1)[0]
        for edge in zip(path[:-1], path[1:], strict=True):
            if shift_code(edge[0], edge[1] & 3, kmer) != edge[1]:
                raise AssertionError("Observed edge violates one-base shift")
            counts[edge] += 1
            fragments[edge].add(fragment)
    graph = nx.DiGraph()
    for edge, count in counts.items():
        if count < min_edge_count:
            continue
        graph.add_edge(
            *edge,
            count=int(count),
            fragments=frozenset(fragments[edge]),
        )
    return ObservedSphere(graph=graph, paths=paths, edge_counts=counts)


def overlap_retrieval(
    paths: list[tuple[int, ...]],
    labels: np.ndarray,
    *,
    use_edges: bool,
    locus_ids: np.ndarray | None = None,
    pair_ids: list[str] | None = None,
) -> dict:
    signatures: list[set[int] | set[tuple[int, int]]] = []
    inverted: dict[int | tuple[int, int], list[int]] = defaultdict(list)
    for index, path in enumerate(paths):
        signature: set[int] | set[tuple[int, int]]
        if use_edges:
            signature = set(zip(path[:-1], path[1:], strict=True))
        else:
            signature = set(path)
        signatures.append(signature)
        for item in signature:
            inverted[item].append(index)

    linked = 0
    top_same_label: list[bool] = []
    top_same_locus: list[bool] = []
    mate_top_hit: list[bool] = []
    mate_lookup: dict[str, set[int]] = defaultdict(set)
    if pair_ids is not None:
        for index, pair_id in enumerate(pair_ids):
            mate_lookup[pair_id].add(index)

    for index, signature in enumerate(signatures):
        candidates: Counter[int] = Counter()
        for item in signature:
            for other in inverted[item]:
                if other != index:
                    candidates[other] += 1
        if not candidates:
            continue
        linked += 1
        top = min(
            candidates,
            key=lambda other: (-candidates[other], other),
        )
        top_same_label.append(bool(labels[top] == labels[index]))
        if locus_ids is not None:
            top_same_locus.append(bool(locus_ids[top] == locus_ids[index]))
        if pair_ids is not None:
            mate_top_hit.append(
                top in (mate_lookup[pair_ids[index]] - {index})
            )

    return {
        "feature": "shift_edges" if use_edges else "kmer_nodes",
        "reads": len(paths),
        "reads_with_overlap_neighbor": linked,
        "overlap_neighbor_fraction": linked / max(1, len(paths)),
        "top1_same_label_among_linked": (
            float(np.mean(top_same_label)) if top_same_label else None
        ),
        "top1_same_label_overall": (
            float(np.sum(top_same_label) / len(paths))
            if top_same_label
            else 0.0
        ),
        "top1_same_locus_among_linked": (
            float(np.mean(top_same_locus)) if top_same_locus else None
        ),
        "top1_same_locus_overall": (
            float(np.sum(top_same_locus) / len(paths))
            if top_same_locus
            else 0.0
        ),
        "mate_top1_among_linked": (
            float(np.mean(mate_top_hit)) if mate_top_hit else None
        ),
    }


def component_diagnostics(
    sphere: ObservedSphere,
    labels: np.ndarray,
    pair_ids: list[str] | None = None,
) -> dict:
    graph = sphere.graph.to_undirected(as_view=True)
    components = list(nx.connected_components(graph))
    node_component = {
        node: component_index
        for component_index, component in enumerate(components)
        for node in component
    }
    read_components = [
        node_component.get(path[0]) if path else None
        for path in sphere.paths
    ]
    component_reads: dict[int, list[int]] = defaultdict(list)
    for index, component in enumerate(read_components):
        if component is not None:
            component_reads[component].append(index)
    multi_read = sum(
        len(indices)
        for indices in component_reads.values()
        if len(indices) > 1
    )
    mixed_components = sum(
        len({int(labels[index]) for index in indices}) > 1
        for indices in component_reads.values()
        if len(indices) > 1
    )
    mate_same_component: list[bool] = []
    if pair_ids is not None:
        groups: dict[str, list[int]] = defaultdict(list)
        for index, pair_id in enumerate(pair_ids):
            groups[pair_id].append(index)
        for indices in groups.values():
            if len(indices) == 2:
                left, right = indices
                mate_same_component.append(
                    read_components[left] is not None
                    and read_components[left] == read_components[right]
                )
    return {
        "nodes": sphere.graph.number_of_nodes(),
        "edges": sphere.graph.number_of_edges(),
        "weak_components": len(components),
        "largest_node_component_fraction": (
            max(map(len, components), default=0)
            / max(1, sphere.graph.number_of_nodes())
        ),
        "reads_in_multi_read_component_fraction": (
            multi_read / max(1, len(sphere.paths))
        ),
        "multi_read_components": sum(
            len(indices) > 1 for indices in component_reads.values()
        ),
        "mixed_label_multi_read_components": int(mixed_components),
        "mate_same_component_fraction": (
            float(np.mean(mate_same_component))
            if mate_same_component
            else None
        ),
    }


def local_linkage_experiment(
    anchor: Assembly,
    target: Assembly,
    seed: int,
) -> dict:
    matches = shared_unique_anchors(
        anchor.longest_contig,
        target.longest_contig,
        max_loci=LOCAL_ANCHORS,
        seed=seed,
    )
    tiles = make_anchor_tiles(anchor, target, matches)
    sphere = build_observed_sphere(tiles.reads, MAIN_K)
    return {
        "isolates": [anchor.entry.isolate, target.entry.isolate],
        "anchors": LOCAL_ANCHORS,
        "reads": len(tiles.reads),
        "node_retrieval": overlap_retrieval(
            sphere.paths,
            tiles.labels,
            use_edges=False,
            locus_ids=tiles.locus_ids,
        ),
        "edge_retrieval": overlap_retrieval(
            sphere.paths,
            tiles.labels,
            use_edges=True,
            locus_ids=tiles.locus_ids,
        ),
        "components": component_diagnostics(
            sphere,
            tiles.labels,
        ),
    }


def global_linkage_experiment(
    assemblies: list[Assembly],
    pairs_per_isolate: int,
    seed: int,
) -> dict:
    rng = np.random.default_rng(seed)
    reads: list[ReadRecord] = []
    for label, assembly in enumerate(assemblies):
        reads.extend(
            simulate_assembly_pairs(
                assembly,
                label,
                pairs_per_isolate,
                rng,
                prefix="sphere_global",
                error_rate=0.002,
            )
        )
    rng.shuffle(reads)
    labels = np.asarray([read.strain for read in reads], dtype=np.int8)
    pair_ids = [read.name.rsplit("/", 1)[0] for read in reads]
    results = {}
    for kmer in (SENSITIVITY_K, MAIN_K):
        sphere = build_observed_sphere(reads, kmer)
        results[str(kmer)] = {
            "node_retrieval": overlap_retrieval(
                sphere.paths,
                labels,
                use_edges=False,
                pair_ids=pair_ids,
            ),
            "edge_retrieval": overlap_retrieval(
                sphere.paths,
                labels,
                use_edges=True,
                pair_ids=pair_ids,
            ),
            "components": component_diagnostics(
                sphere,
                labels,
                pair_ids,
            ),
        }
    return {
        "isolates": [assembly.entry.isolate for assembly in assemblies],
        "pairs_per_isolate": pairs_per_isolate,
        "reads": len(reads),
        "random_same_strain_baseline": 1 / len(assemblies),
        "by_k": results,
    }


def longest_true_run(
    ordered_truth_edges: list[tuple[int, int]],
    observed: set[tuple[int, int]],
) -> float:
    longest = 0
    current = 0
    for edge in ordered_truth_edges:
        if edge in observed:
            current += 1
            longest = max(longest, current)
        else:
            current = 0
    return longest / max(1, len(ordered_truth_edges))


def coverage_sweep(sequence: str, seed: int) -> list[dict]:
    truth_path = sequence_path(sequence, MAIN_K)
    ordered_truth_edges = list(
        zip(truth_path[:-1], truth_path[1:], strict=True)
    )
    truth_edges = set(ordered_truth_edges)
    records = []
    for coverage in COVERAGES:
        for error_rate in ERROR_RATES:
            for replicate in range(COVERAGE_REPLICATES):
                run_seed = (
                    seed
                    + int(coverage * 10_000)
                    + int(error_rate * 1_000_000)
                    + replicate
                )
                rng = np.random.default_rng(run_seed)
                read_count = max(
                    1,
                    round(coverage * len(sequence) / READ_LENGTH),
                )
                counts: Counter[tuple[int, int]] = Counter()
                for _ in range(read_count):
                    start = int(
                        rng.integers(0, len(sequence) - READ_LENGTH + 1)
                    )
                    read = sequence[start : start + READ_LENGTH]
                    if error_rate:
                        read = introduce_substitution_errors(
                            read,
                            error_rate,
                            rng,
                        )
                    path = sequence_path(read, MAIN_K)
                    counts.update(zip(path[:-1], path[1:], strict=True))
                for minimum_count in (1, 2):
                    observed = {
                        edge
                        for edge, count in counts.items()
                        if count >= minimum_count
                    }
                    graph = nx.Graph()
                    graph.add_edges_from(observed)
                    components = list(nx.connected_components(graph))
                    records.append(
                        {
                            "coverage": coverage,
                            "error_rate": error_rate,
                            "replicate": replicate,
                            "minimum_edge_count": minimum_count,
                            "reads": read_count,
                            "observed_edges": len(observed),
                            "true_edge_recall": (
                                len(observed & truth_edges)
                                / len(truth_edges)
                            ),
                            "false_edge_fraction": (
                                len(observed - truth_edges)
                                / max(1, len(observed))
                            ),
                            "largest_component_fraction": (
                                max(map(len, components), default=0)
                                / max(1, graph.number_of_nodes())
                            ),
                            "longest_contiguous_true_run_fraction": (
                                longest_true_run(
                                    ordered_truth_edges,
                                    observed,
                                )
                            ),
                        }
                    )
    return records


def mutate_block(sequence: str, start: int, end: int) -> str:
    substitutions = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return (
        sequence[:start]
        + "".join(substitutions[base] for base in sequence[start:end])
        + sequence[end:]
    )


def bubble_control(seed: int) -> dict:
    rng = np.random.default_rng(seed)
    major = "".join(rng.choice(list(BASES), size=2_000))
    variant_start, variant_end = 900, 930
    minor = mutate_block(major, variant_start, variant_end)
    config = BubbleConfig("sphere_k21_c2_f3", 21, 2, 3)
    observations = []
    for minor_fraction in (0.0, 0.25):
        for replicate in range(3):
            reads = simulate_mixture(
                major,
                minor,
                coverage=20,
                strain_b_fraction=minor_fraction,
                read_length=READ_LENGTH,
                fragment_mean=350,
                fragment_sd=30,
                variant_start=variant_start,
                variant_end=variant_end,
                error_rate=0.002,
                rng=np.random.default_rng(
                    seed + int(minor_fraction * 1000) + replicate
                ),
            )
            evidence, diagnostics = best_graph_bubble(reads, config)
            observations.append(
                {
                    "minor_fraction": minor_fraction,
                    "replicate": replicate,
                    "reads": len(reads),
                    "call": evidence.abstain_reason is None,
                    "evidence": asdict(evidence),
                    "diagnostics": diagnostics,
                }
            )
    positive = [
        row for row in observations if row["minor_fraction"] > 0
    ]
    negative = [
        row for row in observations if row["minor_fraction"] == 0
    ]
    positive_calls = sum(row["call"] for row in positive)
    negative_calls = sum(row["call"] for row in negative)
    return {
        "config": asdict(config),
        "observations": observations,
        "positive_calls": int(positive_calls),
        "positive_libraries": len(positive),
        "negative_calls": int(negative_calls),
        "negative_libraries": len(negative),
        "promising_mechanism_result": (
            positive_calls >= 2 and negative_calls == 0
        ),
    }


def summarize_coverage(records: list[dict]) -> list[dict]:
    groups: dict[tuple[float, float, int], list[dict]] = defaultdict(list)
    for row in records:
        groups[
            (
                row["coverage"],
                row["error_rate"],
                row["minimum_edge_count"],
            )
        ].append(row)
    summaries = []
    metrics = (
        "true_edge_recall",
        "false_edge_fraction",
        "largest_component_fraction",
        "longest_contiguous_true_run_fraction",
    )
    for (coverage, error, minimum), rows in sorted(groups.items()):
        record = {
            "coverage": coverage,
            "error_rate": error,
            "minimum_edge_count": minimum,
            "replicates": len(rows),
        }
        for metric in metrics:
            values = np.asarray([row[metric] for row in rows], dtype=float)
            record[f"mean_{metric}"] = float(np.mean(values))
            record[f"sd_{metric}"] = float(np.std(values, ddof=1))
        summaries.append(record)
    return summaries


def draw_toy_sphere(axis: plt.Axes) -> None:
    graph = universal_sphere(2)
    positions = nx.circular_layout(graph)
    nx.draw_networkx_edges(
        graph,
        positions,
        ax=axis,
        edge_color="#d1d5db",
        alpha=0.35,
        width=0.55,
        arrows=False,
    )
    nx.draw_networkx_nodes(
        graph,
        positions,
        ax=axis,
        node_color="#e5e7eb",
        edgecolors="#6b7280",
        node_size=410,
        linewidths=0.7,
    )
    labels = {code: decode_kmer(code, 2) for code in graph}
    nx.draw_networkx_labels(
        graph,
        positions,
        labels=labels,
        ax=axis,
        font_size=7,
    )
    highlighted = sequence_path("ACGTAC", 2)
    edges = list(zip(highlighted[:-1], highlighted[1:], strict=True))
    nx.draw_networkx_edges(
        graph,
        positions,
        edgelist=edges,
        ax=axis,
        edge_color="#d55e00",
        width=2.7,
        arrows=True,
        arrowsize=12,
        connectionstyle="arc3,rad=0.08",
    )
    nx.draw_networkx_nodes(
        graph,
        positions,
        nodelist=list(dict.fromkeys(highlighted)),
        ax=axis,
        node_color="#fbbf24",
        edgecolors="#92400e",
        node_size=440,
    )
    nx.draw_networkx_labels(
        graph,
        positions,
        labels=labels,
        ax=axis,
        font_size=7,
    )
    axis.set_title(
        "A  Fixed k=2 shift sphere\nhighlight: ACGTAC walk",
        loc="left",
        fontweight="bold",
    )
    axis.axis("off")


def plot_results(path: Path, payload: dict) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(11.5, 8.4))
    draw_toy_sphere(axes[0, 0])

    coverage_axis = axes[0, 1]
    summaries = payload["coverage_summaries"]
    colors = {0.0: "#0072b2", 0.002: "#d55e00"}
    styles = {1: "-", 2: "--"}
    for error in ERROR_RATES:
        for minimum in (1, 2):
            rows = [
                row
                for row in summaries
                if row["error_rate"] == error
                and row["minimum_edge_count"] == minimum
            ]
            coverage_axis.plot(
                [row["coverage"] for row in rows],
                [row["mean_true_edge_recall"] for row in rows],
                marker="o",
                color=colors[error],
                linestyle=styles[minimum],
                label=(
                    f"{error * 100:.1f}% err, "
                    f"support ≥{minimum}"
                ),
            )
    coverage_axis.set_xscale("log")
    coverage_axis.set_ylim(-0.03, 1.03)
    coverage_axis.set_xlabel("Read coverage")
    coverage_axis.set_ylabel("True sphere-edge recall")
    coverage_axis.set_title(
        "B  Path recovery needs traversal density",
        loc="left",
        fontweight="bold",
    )
    coverage_axis.grid(alpha=0.25)
    coverage_axis.legend(frameon=False, fontsize=8)

    linkage_axis = axes[1, 0]
    local = payload["local_linkage"]
    global_k21 = payload["global_linkage"]["by_k"][str(MAIN_K)]
    categories = ["local\nnodes", "local\nedges", "global\nnodes", "global\nedges"]
    linked_values = [
        local["node_retrieval"]["overlap_neighbor_fraction"],
        local["edge_retrieval"]["overlap_neighbor_fraction"],
        global_k21["node_retrieval"]["overlap_neighbor_fraction"],
        global_k21["edge_retrieval"]["overlap_neighbor_fraction"],
    ]
    relevant_values = [
        local["node_retrieval"]["top1_same_locus_overall"],
        local["edge_retrieval"]["top1_same_locus_overall"],
        global_k21["node_retrieval"]["top1_same_label_overall"],
        global_k21["edge_retrieval"]["top1_same_label_overall"],
    ]
    x = np.arange(len(categories))
    width = 0.36
    linkage_axis.bar(
        x - width / 2,
        linked_values,
        width,
        color="#56b4e9",
        label="has overlap neighbor",
    )
    linkage_axis.bar(
        x + width / 2,
        relevant_values,
        width,
        color="#009e73",
        label="top-1 relevant (all reads)",
    )
    linkage_axis.axhline(
        payload["global_linkage"]["random_same_strain_baseline"],
        color="#6b7280",
        linestyle=":",
        linewidth=1,
        label="global strain chance",
    )
    linkage_axis.set_xticks(x)
    linkage_axis.set_xticklabels(categories)
    linkage_axis.set_ylim(0, 1.05)
    linkage_axis.set_ylabel("Fraction")
    linkage_axis.set_title(
        "C  Dense local paths vs sparse global reads",
        loc="left",
        fontweight="bold",
    )
    linkage_axis.legend(frameon=False, fontsize=8)

    bubble_axis = axes[1, 1]
    bubble = payload["bubble_control"]
    bubble_axis.bar(
        ["20×/0×", "20×/5×"],
        [bubble["negative_calls"], bubble["positive_calls"]],
        color=["#999999", "#cc79a7"],
    )
    bubble_axis.set_ylim(0, 3.2)
    bubble_axis.set_yticks([0, 1, 2, 3])
    bubble_axis.set_ylabel("Called libraries (n=3)")
    bubble_axis.set_title(
        "D  Local rejoining-bubble control",
        loc="left",
        fontweight="bold",
    )
    for index, value in enumerate(
        [bubble["negative_calls"], bubble["positive_calls"]]
    ):
        bubble_axis.text(
            index,
            value + 0.08,
            f"{value}/3",
            ha="center",
            fontweight="bold",
        )

    figure.suptitle(
        "K-mer sphere quick test: fixed states, observed trajectories",
        fontsize=14,
        fontweight="bold",
    )
    figure.text(
        0.5,
        0.012,
        (
            "The complete universal graph supplies fixed state identities; "
            "biological structure comes from sample-weighted traversals. "
            "Local relevance means same locus; global relevance means same "
            "strain and is evaluated only among reads with any overlap."
        ),
        ha="center",
        fontsize=8,
    )
    figure.tight_layout(rect=(0, 0.04, 1, 0.96))
    figure.savefig(path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(figure)


def main() -> None:
    args = parse_args()
    started = time.perf_counter()
    args.outdir.mkdir(parents=True, exist_ok=True)
    entries = read_manifest(args.manifest, Path.cwd())
    assemblies = [load_assembly(entry) for entry in entries]
    by_isolate = {
        assembly.entry.isolate: assembly for assembly in assemblies
    }
    hde06 = by_isolate["HDE06"]
    hde04 = by_isolate["HDE04"]

    toy = toy_sphere_diagnostics()
    genome_walk = genome_walk_diagnostics(
        hde06.longest_contig,
        MAIN_K,
    )
    local = local_linkage_experiment(hde06, hde04, args.seed + 10)
    global_result = global_linkage_experiment(
        assemblies,
        args.global_pairs_per_isolate,
        args.seed + 20,
    )
    interval_start = 1_000_000
    interval = hde06.longest_contig[
        interval_start : interval_start + COVERAGE_INTERVAL_BP
    ]
    coverage_records = coverage_sweep(interval, args.seed + 30)
    coverage_summaries = summarize_coverage(coverage_records)
    bubble = bubble_control(args.seed + 40)
    payload = {
        "design": {
            "seed": args.seed,
            "main_k": MAIN_K,
            "sensitivity_k": SENSITIVITY_K,
            "local_anchors": LOCAL_ANCHORS,
            "global_pairs_per_isolate": args.global_pairs_per_isolate,
            "coverage_interval_bp": COVERAGE_INTERVAL_BP,
            "coverage_interval_start_hde06": interval_start,
            "coverages": list(COVERAGES),
            "error_rates": list(ERROR_RATES),
            "coverage_replicates": COVERAGE_REPLICATES,
        },
        "toy_universal_sphere": toy,
        "complete_genome_walk": genome_walk,
        "local_linkage": local,
        "global_linkage": global_result,
        "coverage_records": coverage_records,
        "coverage_summaries": coverage_summaries,
        "bubble_control": bubble,
        "elapsed_seconds": time.perf_counter() - started,
    }
    output = args.outdir / "kmer_sphere_quick_test.json"
    figure = args.outdir / "kmer_sphere_quick_test.png"
    with output.open("w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    plot_results(figure, payload)
    print(f"Wrote {output}")
    print(f"Wrote {figure}")
    print(
        "Walk invariant:",
        genome_walk["valid_transition_fraction"],
        "Bubble:",
        f"{bubble['positive_calls']}/3 positive,",
        f"{bubble['negative_calls']}/3 negative",
    )


if __name__ == "__main__":
    main()
