"""Independent exact-pattern oracle and full-depth neighborhood breadth audit."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import time
from collections import defaultdict, deque
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import MARKER_K, _write_json, file_sha256
from kmer_sphere_v7_neighborhood_audit import TARGETS, _peak_rss_gb
from kmer_sphere_v8_read_validation import (
    BASE_ERROR_RATE,
    BACKGROUND_ACCESSION,
    READ_LENGTH,
    _marker_index,
)
from kmer_sphere_v8b_aggregation import candidate_calls, evidence_metrics
from kmer_sphere_v9_fastq_audit import (
    V7_PANEL,
    V8_PANEL,
    V8B_SELECTION,
    _iter_fastq_pairs,
    _materialize_library,
)


SEED = 20260807
V9_RESULT = Path("results/kmer_sphere_v9_fastq_audit.json")
V10_CATALOG = Path("results/kmer_sphere_v10_catalog_manifest.json")
PANEL_PATH = Path("results/kmer_sphere_v11_panel.json")
RESULT_PATH = Path("results/kmer_sphere_v11_validation.json")
DATA_DIR = Path("data/v11")
PREREGISTRATION = "docs/kmer-sphere-v11-preregistration.md"
OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7"]


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def decode_canonical_code(code: int, kmer: int = MARKER_K) -> str:
    bases = "ACGT"
    return "".join(bases[(int(code) >> (2 * (kmer - index - 1))) & 3]
                   for index in range(kmer))


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class ExactPatternOracle:
    """Aho--Corasick string matcher independent of numeric canonical codes."""

    def __init__(self, marker_codes: np.ndarray, marker_anchor: np.ndarray,
                 marker_island: np.ndarray, anchor_count: int):
        patterns: dict[str, tuple[int, int]] = {}
        for code, anchor, island in zip(marker_codes, marker_anchor, marker_island):
            canonical = decode_canonical_code(int(code))
            value = (int(anchor), int(island))
            for pattern in {canonical, reverse_complement(canonical)}:
                if pattern in patterns and patterns[pattern] != value:
                    raise RuntimeError("independent-oracle pattern collision")
                patterns[pattern] = value
        self.anchor_count = anchor_count
        self.goto: list[dict[str, int]] = [{}]
        self.fail = [0]
        self.output: list[list[tuple[int, int]]] = [[]]
        for pattern, value in patterns.items():
            state = 0
            for base in pattern:
                if base not in self.goto[state]:
                    self.goto[state][base] = len(self.goto)
                    self.goto.append({}); self.fail.append(0); self.output.append([])
                state = self.goto[state][base]
            self.output[state].append(value)
        queue = deque()
        for state in self.goto[0].values():
            queue.append(state)
        while queue:
            state = queue.popleft()
            for base, child in self.goto[state].items():
                queue.append(child)
                fallback = self.fail[state]
                while fallback and base not in self.goto[fallback]:
                    fallback = self.fail[fallback]
                self.fail[child] = self.goto[fallback].get(base, 0)
                self.output[child].extend(self.output[self.fail[child]])
        self.pattern_count = len(patterns)

    def _matches(self, sequence: str) -> set[tuple[int, int]]:
        state = 0
        found: set[tuple[int, int]] = set()
        for base in sequence:
            while state and base not in self.goto[state]:
                state = self.fail[state]
            state = self.goto[state].get(base, 0)
            found.update(self.output[state])
        return found

    def count_pairs(self, pairs: list[tuple[str, str]]) -> np.ndarray:
        counts = np.zeros(self.anchor_count, dtype=np.int64)
        for r1, r2 in pairs:
            by_anchor: dict[int, set[int]] = defaultdict(set)
            for anchor, island in self._matches(r1) | self._matches(r2):
                by_anchor[anchor].add(island)
            for anchor, islands in by_anchor.items():
                if len(islands) >= 2:
                    counts[anchor] += 1
        return counts


def _metrics_calls(counts: np.ndarray, anchor_keys: list[tuple[str, str]], caller: dict):
    metrics = {}
    for label in TARGETS.values():
        indexes = [i for i, key in enumerate(anchor_keys) if key[0] == label]
        metrics[label] = evidence_metrics(counts[indexes])
    return metrics, candidate_calls(metrics, caller)


def _component(accession: str, coverage: float, sizes: dict[str, int]) -> dict:
    return {"accession": accession, "coverage": coverage,
            "weight": coverage * sizes[accession]}


def _truth_labels(accession: str, neighborhoods: dict[str, set[str]]) -> list[str]:
    return sorted(label for label, members in neighborhoods.items() if accession in members)


def prepare_panel(path: Path = PANEL_PATH) -> dict:
    if path.exists():
        return json.loads(path.read_text())
    v7 = json.loads(V7_PANEL.read_text())
    v8 = json.loads(V8_PANEL.read_text())
    selection = json.loads(V8B_SELECTION.read_text())
    catalog = json.loads(V10_CATALOG.read_text())
    caller = selection["selected_candidate"]
    if caller["candidate_id"] != "sparse_o8_t8_c050":
        raise RuntimeError("V11 requires the locked V8b caller")
    row_by_accession = {row["accession"]: row for row in v7["assemblies"]}
    sizes = {accession: row["genome_size"] for accession, row in row_by_accession.items()}
    current = {row["accession"] for row in catalog["current_eligible_assemblies"]}
    neighborhoods = {label: set(row["members"])
                     for label, row in v7["neighborhoods"].items()}
    libraries = []
    for label, accessions in v8["selection"]["representatives"].items():
        for accession in accessions:
            components = [_component(accession, 0.5, sizes),
                          _component(BACKGROUND_ACCESSION, 9.5, sizes)]
            pairs = sum(round(row["coverage"] * sizes[row["accession"]]
                              / (2 * READ_LENGTH)) for row in components)
            libraries.append({
                "library_id": f"low_{label}_{accession}",
                "category": "low_abundance_representative",
                "condition": "low",
                "target_accession": accession,
                "target_label": label,
                "components": components,
                "error_rate": BASE_ERROR_RATE,
                "expected_labels": [label],
                "positive_submitter": row_by_accession[accession]["submitter"],
                "current_in_v10_refseq": accession in current,
                "control": None,
                "seed": _stable_seed(f"library:{label}:{accession}"),
                "uniform_pairs": pairs,
                "full_depth": True,
            })
    seen = set()
    for outside_of, accessions in v8["selection"]["nearest_outside"].items():
        for accession in accessions[:2]:
            if accession in seen:
                continue
            seen.add(accession)
            components = [_component(accession, 10.0, sizes)]
            pairs = round(10.0 * sizes[accession] / (2 * READ_LENGTH))
            libraries.append({
                "library_id": f"boundary_outside_{outside_of}_{accession}",
                "category": "nearest_outside_control",
                "condition": "nearest_outside",
                "target_accession": accession,
                "target_label": None,
                "outside_of_label": outside_of,
                "components": components,
                "error_rate": BASE_ERROR_RATE,
                "expected_labels": _truth_labels(accession, neighborhoods),
                "positive_submitter": None,
                "current_in_v10_refseq": accession in current,
                "control": None,
                "seed": _stable_seed(f"boundary:{outside_of}:{accession}"),
                "uniform_pairs": pairs,
                "full_depth": True,
            })
    libraries.sort(key=lambda row: (_stable_seed(f"order:{row['library_id']}"),
                                    row["library_id"]))
    for order, row in enumerate(libraries):
        row["run_order"] = order
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v11_independent_oracle_full_depth_breadth",
        "status": "frozen_before_v11_oracle_or_breadth_outcomes",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {
            "v7_panel_sha256": file_sha256(V7_PANEL),
            "v8_panel_sha256": file_sha256(V8_PANEL),
            "v8b_selection_sha256": file_sha256(V8B_SELECTION),
            "v9_result_sha256": file_sha256(V9_RESULT),
            "v10_catalog_sha256": file_sha256(V10_CATALOG),
        },
        "caller": caller,
        "oracle": {
            "algorithm": "Aho-Corasick exact DNA string matching",
            "uses_numeric_scan_pairs": False,
            "v9_libraries": 19,
            "expected_library_anchor_comparisons": 19 * 249,
        },
        "breadth": {
            "representative_libraries": 19,
            "nearest_outside_controls": len(libraries) - 19,
            "minor_coverage": 0.5,
            "background_coverage": 9.5,
        },
        "libraries": libraries,
    }
    _write_json(path, payload)
    return payload


def run_independent_oracle(v8: dict, caller: dict) -> tuple[list[dict], dict]:
    started = time.perf_counter()
    marker_codes, marker_anchor, marker_island, anchor_keys = _marker_index(v8)
    oracle = ExactPatternOracle(marker_codes, marker_anchor, marker_island,
                                len(anchor_keys))
    v9 = json.loads(V9_RESULT.read_text())
    results = []
    for frozen in v9["libraries"]:
        artifacts = frozen["artifacts"]
        r1 = Path(artifacts["r1"]); r2 = Path(artifacts["r2"])
        checksums_match = (file_sha256(r1) == artifacts["r1_sha256"]
                           and file_sha256(r2) == artifacts["r2_sha256"])
        counts = np.zeros(len(anchor_keys), dtype=np.int64)
        pair_count = 0
        for pairs in _iter_fastq_pairs(r1, r2):
            counts += oracle.count_pairs(pairs)
            pair_count += len(pairs)
        metrics, calls = _metrics_calls(counts, anchor_keys, caller)
        numeric = np.asarray(frozen["fastq_anchor_counts"], dtype=np.int64)
        results.append({
            "library_id": frozen["library_id"],
            "category": frozen["category"],
            "condition": frozen["condition"],
            "checksums_match": checksums_match,
            "parsed_pairs": pair_count,
            "expected_pairs": frozen["parsed_pairs"],
            "anchor_counts_exact": bool(np.array_equal(counts, numeric)),
            "differing_anchor_counts": int(np.count_nonzero(counts != numeric)),
            "independent_calls": calls,
            "numeric_calls": frozen["fastq_calls"],
            "calls_exact": calls == frozen["fastq_calls"],
            "independent_target_metrics": metrics,
            "independent_anchor_counts": counts.tolist(),
            "numeric_anchor_counts": numeric.tolist(),
        })
    gates = {
        "completed_v9_libraries": len(results) == 19,
        "fastq_checksums_match": all(row["checksums_match"] for row in results),
        "pair_counts_match": all(row["parsed_pairs"] == row["expected_pairs"]
                                 for row in results),
        "all_anchor_counts_exact": all(row["anchor_counts_exact"] for row in results),
        "all_calls_exact": all(row["calls_exact"] for row in results),
    }
    resource = {"elapsed_seconds": time.perf_counter() - started,
                "automaton_states": len(oracle.goto),
                "pattern_count": oracle.pattern_count}
    return results, {"gates": gates, "all_pass": all(gates.values()),
                     "resource": resource}


def run_breadth(panel: dict, v8: dict, outdir: Path, data_dir: Path):
    started = time.perf_counter()
    v7 = json.loads(V7_PANEL.read_text())
    rows = {row["accession"]: row for row in v7["assemblies"]}
    index = _marker_index(v8)
    libraries = [_materialize_library(design, rows, v8, index, data_dir)
                 for design in panel["libraries"]]
    representatives = [row for row in libraries
                       if row["category"] == "low_abundance_representative"]
    boundaries = [row for row in libraries
                  if row["category"] == "nearest_outside_control"]
    source_gates = {}
    for label in TARGETS.values():
        by_source = defaultdict(list)
        for row in representatives:
            if row["target_label"] == label:
                by_source[row["positive_submitter"]].append(row)
        source_gates[label] = all(any(label in row["fastq_calls"] for row in values)
                                  for values in by_source.values())
    absent_false = {label: sum(label in row["fastq_calls"]
                               for row in libraries
                               if label not in row["expected_labels"])
                    for label in TARGETS.values()}
    gates = {
        "completed_libraries": len(libraries) == 23,
        "manifest_fastq_pair_counts_exact": all(
            row["manifest_pairs"] == row["parsed_pairs"] for row in libraries),
        "materializer_fastq_anchor_counts_exact": all(
            row["anchor_counts_exact"] for row in libraries),
        "materializer_fastq_calls_exact": all(
            row["truth_calls"] == row["fastq_calls"] for row in libraries),
        "all_representatives_called": len(representatives) == 19 and all(
            row["fastq_calls"] == row["expected_labels"] for row in representatives),
        "all_source_cohorts_called": all(source_gates.values()),
        "boundary_truth_exact": len(boundaries) == 4 and all(
            row["fastq_calls"] == row["expected_labels"] for row in boundaries),
        "zero_absent_label_false_calls": all(value == 0 for value in absent_false.values()),
        "peak_rss_below_16gb": _peak_rss_gb() < 16.0,
    }
    resource = {"elapsed_seconds": time.perf_counter() - started,
                "peak_rss_gb": _peak_rss_gb(),
                "materialized_pairs": sum(row["parsed_pairs"] for row in libraries)}
    return libraries, {"gates": gates, "all_pass": all(gates.values()),
                       "source_cohort_pass": source_gates,
                       "absent_label_false_calls": absent_false,
                       "resource": resource}


def _style_axes(axes):
    for ax in np.ravel(axes):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)


def plot_summary(payload: dict, png: Path, pdf: Path):
    oracle = payload["oracle_libraries"]
    breadth = [row for row in payload["breadth_libraries"]
               if row["category"] == "low_abundance_representative"]
    boundaries = [row for row in payload["breadth_libraries"]
                  if row["category"] == "nearest_outside_control"]
    figure, axes = plt.subplots(2, 2, figsize=(10.5, 8.0))
    numeric = np.concatenate([row["numeric_anchor_counts"] for row in oracle])
    independent = np.concatenate([row["independent_anchor_counts"] for row in oracle])
    axes[0, 0].scatter(numeric, independent, s=9, alpha=.35, color=OKABE_ITO[0])
    maximum = max(1, int(max(numeric.max(), independent.max())))
    axes[0, 0].plot([0, maximum], [0, maximum], "--", color="black", lw=1)
    axes[0, 0].set(xlabel="Numeric scanner count", ylabel="Independent oracle count",
                   title="A  Independent algorithm agreement")
    for label, color, marker in (("HDE04", OKABE_ITO[0], "o"),
                                  ("HDE06", OKABE_ITO[1], "s")):
        rows = [row for row in breadth if row["target_label"] == label]
        occupancy = [row["fastq_target_metrics"][label]["anchors_with_any_phased_fragment"]
                     for row in rows]
        mass = [row["fastq_target_metrics"][label]["total_phased_fragments"]
                for row in rows]
        current = [row["current_in_v10_refseq"] for row in rows]
        for x, y, active in zip(occupancy, mass, current):
            axes[0, 1].scatter(x, y, color=color, marker=marker, s=42,
                               facecolors=color if active else "none",
                               label=label if label not in axes[0, 1].get_legend_handles_labels()[1]
                               else None)
    axes[0, 1].axvline(8, color="black", ls="--", lw=1)
    axes[0, 1].axhline(8, color="black", ls="--", lw=1)
    axes[0, 1].set(xlabel="Occupied anchors", ylabel="Total phased fragments",
                   title="B  Full-depth 0.5x evidence margins")
    axes[0, 1].legend(frameon=False)
    labels = [row["target_accession"] for row in breadth]
    effective = [row["fastq_target_metrics"][row["target_label"]]["effective_anchor_count"]
                 for row in breadth]
    order = np.argsort(effective)
    colors = [OKABE_ITO[0] if breadth[i]["target_label"] == "HDE04"
              else OKABE_ITO[1] for i in order]
    axes[1, 0].barh(np.arange(len(order)), [effective[i] for i in order], color=colors)
    axes[1, 0].set_yticks(np.arange(len(order)), [labels[i] for i in order], fontsize=7)
    axes[1, 0].axvline(8, color="black", ls="--", lw=1)
    axes[1, 0].set(xlabel="Effective anchor count",
                   title="C  Independent branch bandwidth")
    matrix = np.zeros((len(boundaries), 2), dtype=int)
    for i, row in enumerate(boundaries):
        for j, label in enumerate(("HDE04", "HDE06")):
            expected = label in row["expected_labels"]
            called = label in row["fastq_calls"]
            matrix[i, j] = 2 if expected and called else (1 if not expected and not called else 0)
    axes[1, 1].imshow(matrix, cmap=plt.matplotlib.colors.ListedColormap(
        ["#D55E00", "#BDBDBD", "#009E73"]), vmin=0, vmax=2, aspect="auto")
    axes[1, 1].set_xticks([0, 1], ["HDE04", "HDE06"])
    axes[1, 1].set_yticks(range(len(boundaries)),
                         [row["target_accession"] for row in boundaries], fontsize=8)
    axes[1, 1].set_title("D  Boundary truth/call matrix")
    for i, row in enumerate(boundaries):
        for j, label in enumerate(("HDE04", "HDE06")):
            axes[1, 1].text(j, i, "call" if label in row["fastq_calls"] else "–",
                            ha="center", va="center", fontsize=8)
    _style_axes(axes)
    figure.suptitle("V11 independent oracle and full-depth breadth", fontsize=14)
    figure.tight_layout(rect=(0, 0, 1, .97))
    figure.savefig(png, dpi=300); figure.savefig(pdf); plt.close(figure)


def plot_breadth(payload: dict, png: Path, pdf: Path):
    rows = [row for row in payload["breadth_libraries"]
            if row["category"] == "low_abundance_representative"]
    rows.sort(key=lambda row: (row["target_label"],
                               row["fastq_target_metrics"][row["target_label"]]
                               ["anchors_with_any_phased_fragment"]))
    figure, axes = plt.subplots(1, 3, figsize=(12, 6.5), sharey=True)
    y = np.arange(len(rows)); labels = [row["target_accession"] for row in rows]
    colors = [OKABE_ITO[0] if row["target_label"] == "HDE04" else OKABE_ITO[1]
              for row in rows]
    occupancy = [row["fastq_target_metrics"][row["target_label"]]
                 ["anchors_with_any_phased_fragment"] for row in rows]
    mass = [row["fastq_target_metrics"][row["target_label"]]
            ["total_phased_fragments"] for row in rows]
    concentration = [row["fastq_target_metrics"][row["target_label"]]
                     ["maximum_single_anchor_fraction"] for row in rows]
    for ax, values, threshold, title in (
        (axes[0], occupancy, 8, "A  Occupied anchors"),
        (axes[1], mass, 8, "B  Phased fragment mass"),
        (axes[2], concentration, .5, "C  Maximum anchor fraction"),
    ):
        ax.barh(y, values, color=colors)
        ax.axvline(threshold, color="black", ls="--", lw=1)
        ax.set_title(title); ax.set_xlabel("Count" if ax is not axes[2] else "Fraction")
    axes[0].set_yticks(y, labels, fontsize=8)
    _style_axes(axes)
    figure.suptitle("V11 per-genome 0.5x full-depth evidence", fontsize=14)
    figure.tight_layout(rect=(0, 0, 1, .96))
    figure.savefig(png, dpi=300); figure.savefig(pdf); plt.close(figure)


def run(panel_path: Path = PANEL_PATH, outdir: Path = Path("results"),
        data_dir: Path = DATA_DIR) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    if panel["status"] != "frozen_before_v11_oracle_or_breadth_outcomes":
        raise RuntimeError("V11 panel is not frozen")
    v8 = json.loads(V8_PANEL.read_text()); v8["caller"] = panel["caller"]
    oracle_rows, oracle_summary = run_independent_oracle(v8, panel["caller"])
    breadth_rows, breadth_summary = run_breadth(panel, v8, outdir, data_dir)
    all_pass = oracle_summary["all_pass"] and breadth_summary["all_pass"]
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v11_independent_oracle_full_depth_breadth",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "oracle_summary": oracle_summary,
        "breadth_summary": breadth_summary,
        "all_pass": all_pass,
        "advance_to_empirical_or_future_catalog_validation": all_pass,
        "advance_to_open_world_claim": False,
        "oracle_libraries": oracle_rows,
        "breadth_libraries": breadth_rows,
        "resource": {"elapsed_seconds": time.perf_counter() - started,
                     "peak_rss_gb": _peak_rss_gb()},
        "limitations": [
            "The independent oracle validates exact sequence matching but is not a coordinate-level materializer oracle.",
            "Breadth genomes were already used to define frozen neighborhoods and are not external biological validation.",
            "Libraries simulate substitutions and fixed inserts, not empirical qualities, indels or laboratory bias.",
            "V11 supports neighborhood labels only and makes no terminal-strain or open-world claim.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    result_path = outdir / RESULT_PATH.name
    _write_json(result_path, payload)
    plot_summary(payload, outdir / "kmer_sphere_v11_summary.png",
                 outdir / "kmer_sphere_v11_summary.pdf")
    plot_breadth(payload, outdir / "kmer_sphere_v11_breadth.png",
                 outdir / "kmer_sphere_v11_breadth.pdf")
    print(json.dumps({"oracle_all_pass": oracle_summary["all_pass"],
        "breadth_all_pass": breadth_summary["all_pass"], "all_pass": all_pass,
        "elapsed_seconds": payload["resource"]["elapsed_seconds"]}, indent=2))
    return payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-panel", action="store_true")
    parser.add_argument("--panel", type=Path, default=PANEL_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR)
    args = parser.parse_args()
    if args.prepare_panel:
        panel = prepare_panel(args.panel)
        print(json.dumps({"panel": str(args.panel),
            "libraries": len(panel["libraries"]), "oracle": panel["oracle"]}, indent=2))
    else:
        run(args.panel, args.outdir, args.data_dir)


if __name__ == "__main__":
    main()
