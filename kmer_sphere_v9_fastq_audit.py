"""Materialized gzip FASTQ equivalence audit for the frozen V8b caller."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import (
    MARKER_K,
    _write_json,
    canonical_codes_with_positions,
    file_sha256,
    load_fasta,
)
from kmer_sphere_v7_neighborhood_audit import TARGETS, _peak_rss_gb
from kmer_sphere_v8_read_validation import (
    BASE_ERROR_RATE,
    BACKGROUND_ACCESSION,
    HIGH_ERROR_RATE,
    INSERT_LENGTH,
    READ_LENGTH,
    _marker_index,
)
from kmer_sphere_v8b_aggregation import candidate_calls, evidence_metrics


SEED = 20260805
PAIRS_PER_LIBRARY = 10_000
V7_PANEL = Path("results/kmer_sphere_v7_neighborhood_panel.json")
V8_PANEL = Path("results/kmer_sphere_v8_read_panel.json")
V8B_SELECTION = Path("results/kmer_sphere_v8b_selection.json")
PANEL_PATH = Path("results/kmer_sphere_v9_fastq_panel.json")
RESULT_PATH = Path("results/kmer_sphere_v9_fastq_audit.json")
DATA_DIR = Path("data/v9")
PREREGISTRATION = "docs/kmer-sphere-v9-fastq-preregistration.md"
BASES = np.asarray(list("ACGT"))


def _seed(text: str) -> int:
    value = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(value[:8], "big") & ((1 << 63) - 1)


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def _mutate(sequence: str, rate: float, rng: np.random.Generator) -> str:
    if rate <= 0:
        return sequence
    chars = np.asarray(list(sequence))
    indexes = np.flatnonzero(rng.random(len(chars)) < rate)
    for index in indexes:
        current = chars[index]
        choices = BASES[BASES != current]
        chars[index] = rng.choice(choices)
    return "".join(chars)


def _library_design(v8: dict) -> list[dict]:
    representatives = v8["selection"]["representatives"]
    nearest = v8["selection"]["nearest_outside"]
    rows = []

    def add(library_id, category, condition, components, error_rate=BASE_ERROR_RATE,
            control=None, expected_labels=None):
        rows.append({
            "library_id": library_id,
            "category": category,
            "condition": condition,
            "components": components,
            "error_rate": error_rate,
            "control": control,
            "expected_labels": expected_labels or [],
            "seed": _seed(library_id),
            "uniform_pairs": PAIRS_PER_LIBRARY,
        })

    for label, accessions in representatives.items():
        accession = accessions[0]
        for condition, minor, error in (
            ("standard", 3.0, BASE_ERROR_RATE),
            ("low", 0.5, BASE_ERROR_RATE),
            ("high_error", 3.0, HIGH_ERROR_RATE),
        ):
            add(f"{label}_{condition}", "biological_positive", condition,
                [{"accession": accession, "weight": minor},
                 {"accession": BACKGROUND_ACCESSION, "weight": 10.0 - minor}],
                error, expected_labels=[label])
        add(f"{label}_boundary_low", "biological_positive", "boundary_low",
            [{"accession": accessions[-1], "weight": 0.5},
             {"accession": BACKGROUND_ACCESSION, "weight": 9.5}],
            expected_labels=[label])

    hde04 = representatives["HDE04"][0]
    hde06 = representatives["HDE06"][0]
    for name, error in (("standard", BASE_ERROR_RATE), ("high_error", HIGH_ERROR_RATE)):
        add(f"dual_{name}", "dual_positive", f"dual_{name}",
            [{"accession": hde04, "weight": 1.5},
             {"accession": hde06, "weight": 1.5},
             {"accession": BACKGROUND_ACCESSION, "weight": 7.0}], error,
            expected_labels=["HDE04", "HDE06"])
    add("background", "negative", "background",
        [{"accession": BACKGROUND_ACCESSION, "weight": 10.0}])
    for label in TARGETS.values():
        add(f"nearest_outside_{label}", "boundary", "nearest_outside",
            [{"accession": nearest[label][0], "weight": 10.0}])
        for kind in ("broad_eight", "one_anchor", "two_anchor"):
            expected = [label] if kind == "broad_eight" else []
            add(f"control_{kind}_{label}", "mechanism_control", kind,
                [{"accession": BACKGROUND_ACCESSION, "weight": 10.0}],
                control={"type": kind, "target": label}, expected_labels=expected)
    rows.sort(key=lambda row: (_seed(f"order:{row['library_id']}"), row["library_id"]))
    for index, row in enumerate(rows):
        row["run_order"] = index
    return rows


def prepare_panel(path: Path = PANEL_PATH) -> dict:
    if path.exists():
        return json.loads(path.read_text())
    v8 = json.loads(V8_PANEL.read_text())
    selection = json.loads(V8B_SELECTION.read_text())
    selected = selection["selected_candidate"]
    if not selected or selected["candidate_id"] != "sparse_o8_t8_c050":
        raise RuntimeError("V9 requires the locked V8b sparse_o8_t8_c050 caller")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v9_materialized_fastq_equivalence",
        "status": "frozen_before_manifest_or_fastq_generation",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {
            "v7_panel_sha256": file_sha256(V7_PANEL),
            "v8_panel_sha256": file_sha256(V8_PANEL),
            "v8b_selection_sha256": file_sha256(V8B_SELECTION),
        },
        "parameters": {
            "read_length": READ_LENGTH,
            "insert_length": INSERT_LENGTH,
            "uniform_pairs_per_library": PAIRS_PER_LIBRARY,
            "caller": selected,
        },
        "libraries": _library_design(v8),
    }
    _write_json(path, payload)
    return payload


def scan_pairs(pairs: list[tuple[str, str]], marker_codes: np.ndarray,
               marker_anchor: np.ndarray, marker_island: np.ndarray,
               anchor_count: int) -> np.ndarray:
    """Count once per pair/anchor when at least two marker islands are present."""
    if not pairs:
        return np.zeros(anchor_count, dtype=np.int64)
    segment_length = 2 * READ_LENGTH + 2
    sequence = "".join(r1 + "N" + r2 + "N" for r1, r2 in pairs)
    codes, positions = canonical_codes_with_positions(sequence, MARKER_K)
    indexes = np.searchsorted(marker_codes, codes)
    valid = indexes < len(marker_codes)
    matched = valid.copy()
    matched[valid] = marker_codes[indexes[valid]] == codes[valid]
    if not matched.any():
        return np.zeros(anchor_count, dtype=np.int64)
    marker_indexes = indexes[matched]
    pair_indexes = positions[matched] // segment_length
    group = pair_indexes * anchor_count + marker_anchor[marker_indexes]
    island_base = int(marker_island.max()) + 1
    distinct = np.unique(group * island_base + marker_island[marker_indexes])
    groups, island_counts = np.unique(distinct // island_base, return_counts=True)
    supported = groups[island_counts >= 2] % anchor_count
    return np.bincount(supported, minlength=anchor_count).astype(np.int64)


def _target_calls(counts: np.ndarray, anchor_keys: list[tuple[str, str]], caller: dict):
    metrics = {}
    for label in TARGETS.values():
        indexes = [i for i, key in enumerate(anchor_keys) if key[0] == label]
        metrics[label] = evidence_metrics(counts[indexes])
    return metrics, candidate_calls(metrics, caller)


def _component_pair_counts(components: list[dict], total: int) -> list[int]:
    weights = np.asarray([row["weight"] for row in components], dtype=float)
    raw = total * weights / weights.sum()
    counts = np.floor(raw).astype(int)
    for index in np.argsort(-(raw - counts))[:total - int(counts.sum())]:
        counts[index] += 1
    return counts.tolist()


def _synthetic_pairs(control: dict | None, v8: dict) -> list[tuple[str, str, str]]:
    if not control:
        return []
    anchors = v8["signatures"][control["target"]]
    if control["type"] == "broad_eight":
        chosen, repeats = anchors[:8], 1
    elif control["type"] == "one_anchor":
        chosen, repeats = anchors[:1], 20
    else:
        chosen, repeats = anchors[:2], 20
    rows = []
    for anchor in chosen:
        read = anchor["sequence"][:READ_LENGTH].ljust(READ_LENGTH, "A")
        for _ in range(repeats):
            rows.append((read, "A" * READ_LENGTH, anchor["anchor_id"]))
    return rows


def _iter_fastq_pairs(r1_path: Path, r2_path: Path, batch_size: int = 2000):
    with gzip.open(r1_path, "rt") as left, gzip.open(r2_path, "rt") as right:
        batch = []
        while True:
            l = [left.readline().rstrip() for _ in range(4)]
            r = [right.readline().rstrip() for _ in range(4)]
            if not l[0] and not r[0]:
                break
            if not all(l) or not all(r) or l[2] != "+" or r[2] != "+":
                raise ValueError("truncated or malformed FASTQ pair")
            if l[0].removesuffix("/1") != r[0].removesuffix("/2"):
                raise ValueError("R1/R2 read names do not match")
            if len(l[1]) != READ_LENGTH or len(r[1]) != READ_LENGTH:
                raise ValueError("unexpected read length")
            batch.append((l[1], r[1]))
            if len(batch) == batch_size:
                yield batch
                batch = []
        if batch:
            yield batch


def _materialize_library(design: dict, rows: dict, v8: dict, marker_index: tuple,
                         data_dir: Path) -> dict:
    marker_codes, marker_anchor, marker_island, anchor_keys = marker_index
    rng = np.random.default_rng(design["seed"])
    data_dir.mkdir(parents=True, exist_ok=True)
    prefix = data_dir / design["library_id"]
    r1_path = Path(f"{prefix}_R1.fastq.gz")
    r2_path = Path(f"{prefix}_R2.fastq.gz")
    manifest_path = Path(f"{prefix}_manifest.jsonl.gz")
    fasta_cache = {}
    truth = np.zeros(len(anchor_keys), dtype=np.int64)
    pair_index = 0
    batch = []

    def flush():
        nonlocal truth, batch
        truth += scan_pairs(batch, marker_codes, marker_anchor, marker_island, len(anchor_keys))
        batch = []

    with gzip.open(r1_path, "wt", compresslevel=6) as out1, \
         gzip.open(r2_path, "wt", compresslevel=6) as out2, \
         gzip.open(manifest_path, "wt", compresslevel=6) as manifest:
        component_counts = _component_pair_counts(
            design["components"], design["uniform_pairs"]
        )
        for component, count in zip(design["components"], component_counts):
            accession = component["accession"]
            if accession not in fasta_cache:
                fasta_cache[accession] = load_fasta(Path(rows[accession]["fasta_path"]))
            contig_ids, sequences = fasta_cache[accession]
            valid = np.asarray([max(0, len(seq) - INSERT_LENGTH + 1) for seq in sequences])
            cumulative = np.cumsum(valid)
            for _ in range(count):
                global_start = int(rng.integers(int(cumulative[-1])))
                contig = int(np.searchsorted(cumulative, global_start, side="right"))
                prior = int(cumulative[contig - 1]) if contig else 0
                start = global_start - prior
                fragment = sequences[contig][start:start + INSERT_LENGTH]
                r1 = _mutate(fragment[:READ_LENGTH], design["error_rate"], rng)
                r2 = _mutate(_reverse_complement(fragment[-READ_LENGTH:]),
                             design["error_rate"], rng)
                name = f"{design['library_id']}:{pair_index}"
                out1.write(f"@{name}/1\n{r1}\n+\n{'I' * READ_LENGTH}\n")
                out2.write(f"@{name}/2\n{r2}\n+\n{'I' * READ_LENGTH}\n")
                manifest.write(json.dumps({"read_id": name, "accession": accession,
                    "contig": contig_ids[contig], "start": start,
                    "r1_sha256": hashlib.sha256(r1.encode()).hexdigest(),
                    "r2_sha256": hashlib.sha256(r2.encode()).hexdigest()}) + "\n")
                batch.append((r1, r2)); pair_index += 1
                if len(batch) == 2000:
                    flush()
        for r1, r2, anchor_id in _synthetic_pairs(design["control"], v8):
            name = f"{design['library_id']}:{pair_index}"
            out1.write(f"@{name}/1\n{r1}\n+\n{'I' * READ_LENGTH}\n")
            out2.write(f"@{name}/2\n{r2}\n+\n{'I' * READ_LENGTH}\n")
            manifest.write(json.dumps({"read_id": name, "synthetic_anchor": anchor_id,
                "r1_sha256": hashlib.sha256(r1.encode()).hexdigest(),
                "r2_sha256": hashlib.sha256(r2.encode()).hexdigest()}) + "\n")
            batch.append((r1, r2)); pair_index += 1
        flush()
    observed = np.zeros(len(anchor_keys), dtype=np.int64)
    parsed_pairs = 0
    for pairs in _iter_fastq_pairs(r1_path, r2_path):
        observed += scan_pairs(pairs, marker_codes, marker_anchor, marker_island, len(anchor_keys))
        parsed_pairs += len(pairs)
    truth_metrics, truth_calls = _target_calls(truth, anchor_keys, v8["caller"])
    observed_metrics, observed_calls = _target_calls(observed, anchor_keys, v8["caller"])
    return {
        **design,
        "manifest_pairs": pair_index,
        "parsed_pairs": parsed_pairs,
        "truth_calls": truth_calls,
        "fastq_calls": observed_calls,
        "truth_target_metrics": truth_metrics,
        "fastq_target_metrics": observed_metrics,
        "anchor_counts_exact": bool(np.array_equal(truth, observed)),
        "differing_anchor_counts": int(np.count_nonzero(truth != observed)),
        "truth_anchor_counts": truth.tolist(),
        "fastq_anchor_counts": observed.tolist(),
        "artifacts": {
            "r1": str(r1_path), "r1_sha256": file_sha256(r1_path),
            "r2": str(r2_path), "r2_sha256": file_sha256(r2_path),
            "manifest": str(manifest_path), "manifest_sha256": file_sha256(manifest_path),
        },
    }


def _plot(payload: dict, path: Path):
    rows = payload["libraries"]
    truth = np.concatenate([row["truth_anchor_counts"] for row in rows])
    observed = np.concatenate([row["fastq_anchor_counts"] for row in rows])
    figure, axes = plt.subplots(1, 2, figsize=(10, 4.3))
    axes[0].scatter(truth, observed, s=10, alpha=.35)
    maximum = max(1, int(max(truth.max(), observed.max())))
    axes[0].plot([0, maximum], [0, maximum], "--", color="black", lw=1)
    axes[0].set(xlabel="manifest-oracle anchor count", ylabel="FASTQ caller anchor count",
                title="All library × anchor pairs")
    values = [sum(row["truth_calls"] != row["fastq_calls"] for row in rows),
              sum(not row["anchor_counts_exact"] for row in rows),
              sum(row["manifest_pairs"] != row["parsed_pairs"] for row in rows)]
    axes[1].bar(["call", "anchor count", "pair count"], values,
                color=["#377eb8", "#4daf4a", "#984ea3"])
    for i, value in enumerate(values):
        axes[1].text(i, value + .03, str(value), ha="center")
    axes[1].set_ylim(0, max(1, max(values) + 1))
    axes[1].set(title="Libraries with disagreement", ylabel="library count")
    figure.suptitle("V9 materialized FASTQ equivalence")
    figure.tight_layout(); figure.savefig(path, dpi=180); plt.close(figure)


def run(panel_path: Path = PANEL_PATH, outdir: Path = Path("results"),
        data_dir: Path = DATA_DIR) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    if panel["status"] != "frozen_before_manifest_or_fastq_generation":
        raise RuntimeError("V9 panel is not frozen")
    v8 = json.loads(V8_PANEL.read_text())
    v8["caller"] = panel["parameters"]["caller"]
    v7 = json.loads(V7_PANEL.read_text())
    rows = {row["accession"]: row for row in v7["assemblies"]}
    index = _marker_index(v8)
    libraries = [_materialize_library(row, rows, v8, index, data_dir)
                 for row in panel["libraries"]]
    broad = [row for row in libraries if row["condition"] == "broad_eight"]
    narrow = [row for row in libraries if row["condition"] in {"one_anchor", "two_anchor"}]
    gates = {
        "completed_libraries": len(libraries) == len(panel["libraries"]),
        "pair_counts_exact": all(r["manifest_pairs"] == r["parsed_pairs"] for r in libraries),
        "all_anchor_counts_exact": all(r["anchor_counts_exact"] for r in libraries),
        "all_calls_exact": all(r["truth_calls"] == r["fastq_calls"] for r in libraries),
        "broad_controls_call": all(r["fastq_calls"] == r["expected_labels"] for r in broad)
                               and len(broad) == 2,
        "narrow_controls_abstain": all(not r["fastq_calls"] for r in narrow)
                                    and len(narrow) == 4,
        "artifact_checksums_recorded": all(all(r["artifacts"].get(k) for k in
            ("r1_sha256", "r2_sha256", "manifest_sha256")) for r in libraries),
        "peak_rss_below_16gb": _peak_rss_gb() < 16.0,
    }
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v9_materialized_fastq_equivalence",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "gates": gates,
        "all_pass": all(gates.values()),
        "advance_to_full_depth_fastq_and_catalog_delta": all(gates.values()),
        "libraries": libraries,
        "resource": {"elapsed_seconds": time.perf_counter() - started,
                     "peak_rss_gb": _peak_rss_gb()},
        "limitations": [
            "Pipeline-scale 10,000-pair libraries do not reproduce V8 biological coverage.",
            "The audit tests substitutions but not indels or empirical quality-dependent errors.",
            "The same known genomes are used; this is implementation equivalence, not open-world validation.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    _write_json(outdir / RESULT_PATH.name, payload)
    _plot(payload, outdir / "kmer_sphere_v9_fastq_summary.png")
    print(json.dumps({"libraries": len(libraries), "all_pass": payload["all_pass"],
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
        print(json.dumps({"panel": str(args.panel), "libraries": len(panel["libraries"])}, indent=2))
    else:
        run(args.panel, args.outdir, args.data_dir)


if __name__ == "__main__":
    main()
