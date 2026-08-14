"""Freeze and run V21 local sphere-path reconstruction validation."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import resource
import subprocess
import sys
import time
from dataclasses import asdict
from itertools import product
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO

from helixatlas_path import PairObservation, SolverConfig, reconstruct_secondary_path
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/10"
PREREG = Path("docs/kmer-sphere-v21-path-reconstruction-preregistration.md")
CONTRACT = Path("results/kmer_sphere_v21_path_reconstruction_contract.json")
V16_CONTRACT = Path("results/kmer_sphere_v16_unselected_genome_contract.json")
V20R_CONTRACT = Path("results/kmer_sphere_v20r_sphere_flow_contract.json")
V19_MANIFEST = Path("release/helixatlas-strain-caller-v1.0.0/release_manifest.json")
SEED = 2026081501
LOCAL_LENGTH = 600
KMER = 21
CONTRACT_SHA256 = "b4ed080586844b29ba2a6a8e9b9c826e028a38e8772455553334fad12ff7f619"
DEVELOPMENT = Path("results/kmer_sphere_v21_path_reconstruction_development.json")
SELECTION = Path("results/kmer_sphere_v21_path_reconstruction_selection.json")
HELDOUT = Path("results/kmer_sphere_v21_path_reconstruction_heldout.json")
DIAGNOSTIC = Path("results/kmer_sphere_v21_path_observability_diagnostic.json")
FIGURE = Path("results/kmer_sphere_v21_path_reconstruction_summary.png")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def text_sha256(value: str) -> str:
    return hashlib.sha256(value.encode("ascii")).hexdigest()


def load_longest(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        records = list(SeqIO.parse(handle, "fasta"))
    if not records:
        raise RuntimeError(f"empty FASTA: {path}")
    return str(max(records, key=lambda row: len(row.seq)).seq).upper()


def mutate(local: str, kind: str, donor: str | None = None) -> tuple[str, dict]:
    if kind == "substitution":
        start, end = 285, 315
        mapping = str.maketrans("ACGT", "CGTA")
        replacement = local[start:end].translate(mapping)
        metadata = {"start": start, "end": end, "operation": "base_cycle"}
    elif kind == "tandem_repeat_proxy":
        start, end = 275, 325
        motif = local[245:255]
        replacement = motif * 5
        metadata = {"start": start, "end": end, "operation": "five_copy_local_motif", "motif_sha256": text_sha256(motif)}
    elif kind == "hgt_proxy":
        if donor is None:
            raise ValueError("hgt_proxy requires donor sequence")
        start, end = 275, 325
        replacement = donor
        metadata = {"start": start, "end": end, "operation": "frozen_donor_segment", "donor_segment_sha256": text_sha256(donor)}
    else:
        raise ValueError(kind)
    alternate = local[:start] + replacement + local[end:]
    if len(alternate) != len(local) or alternate == local:
        raise RuntimeError("invalid alternate construction")
    return alternate, metadata


def choose_loci(sequence: str, accession: str, donor_sequence: str) -> list[dict]:
    rng = np.random.default_rng(int.from_bytes(hashlib.sha256(f"{SEED}:{accession}".encode()).digest()[:8], "big"))
    kinds = ("substitution", "tandem_repeat_proxy", "hgt_proxy")
    output = []
    candidates = rng.permutation(np.arange(2000, len(sequence) - 2000, 997))
    for position in candidates:
        if len(output) == len(kinds):
            break
        start = int(position) - LOCAL_LENGTH // 2
        local = sequence[start : start + LOCAL_LENGTH]
        if len(local) != LOCAL_LENGTH or set(local) != set(local) & set("ACGT"):
            continue
        entry, exit_node = local[260:280], local[340:360]
        if sequence.count(entry) != 1 or sequence.count(exit_node) != 1:
            continue
        if any(abs(start - row["contig_start"]) < 2000 for row in output):
            continue
        kind = kinds[len(output)]
        donor = donor_sequence[1000 + (int(position) % (len(donor_sequence) - 2050)) :][:50] if kind == "hgt_proxy" else None
        if donor is not None and (len(donor) != 50 or set(donor) - set("ACGT")):
            continue
        alternate, transform = mutate(local, kind, donor)
        output.append(
            {
                "locus_id": f"{accession}_{kind}",
                "context": kind,
                "contig_start": start,
                "local_length": LOCAL_LENGTH,
                "local_sha256": text_sha256(local),
                "alternate_sha256": text_sha256(alternate),
                "entry_node": entry,
                "exit_node": exit_node,
                "transform": transform,
            }
        )
    if len(output) != len(kinds):
        raise RuntimeError(f"could not freeze three loci for {accession}")
    return output


def prepare_contract() -> dict:
    source = json.loads(V16_CONTRACT.read_text())
    panel = source["genome_panel"]
    split_map = {
        row["accession"]: ("development" if index in (0, 2, 4, 6) else "heldout")
        for index, row in enumerate(panel)
    }
    sequences = {row["accession"]: load_longest(Path(row["fasta_path"])) for row in panel}
    frozen = []
    for index, row in enumerate(panel):
        donor_row = panel[(index + 3) % len(panel)]
        loci = choose_loci(sequences[row["accession"]], row["accession"], sequences[donor_row["accession"]])
        for locus in loci:
            if locus["context"] == "hgt_proxy":
                locus["donor_accession"] = donor_row["accession"]
        frozen.append(
            {
                "accession": row["accession"],
                "prior_category": row["category"],
                "split": split_map[row["accession"]],
                "fasta_path": row["fasta_path"],
                "fasta_sha256": row["fasta_sha256"],
                "longest_contig_sha256": text_sha256(sequences[row["accession"]]),
                "loci": loci,
            }
        )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21_local_path_reconstruction",
        "status": "frozen_before_simulation_development_or_heldout_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "source genome; loci/factor cells/seeds are nested technical observations",
        "panel": frozen,
        "parameters": {
            "kmer": KMER,
            "local_length": LOCAL_LENGTH,
            "read_length": 150,
            "dominant_depth": 10.0,
            "alternate_depths": [0.1, 0.25, 0.5, 1.0],
            "error_rates": [0.002, 0.01],
            "insert_means": [250, 500],
            "insert_sd": 30,
            "sample_types": ["two_strain", "no_target"],
            "technical_seeds": [2026081502, 2026081503],
            "sphere_grid": {
                "beam_width": [16, 32, 64],
                "minimum_fragments": [1, 2],
                "minimum_score_margin": [0.0, 0.10, 0.25],
            },
            "de_novo_grid": {"minimum_edge_count": [2, 3], "beam_width": [32, 64]},
            "maximum_path_edges": 220,
        },
        "gates": {
            "noninferiority_margin": -0.10,
            "minimum_each_genome_exact_at_1x": 0.20,
            "maximum_chimera_rate": 0.02,
            "maximum_no_target_false_alternate_rate": 0.02,
            "minimum_0_1x_correct_or_abstain": 0.80,
            "paired_not_worse_than_broken_link": True,
            "peak_rss_gib_max": 2.0,
            "full_regression": True,
            "v19_v20r_unchanged": True,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V16_CONTRACT): sha256(V16_CONTRACT),
            str(V20R_CONTRACT): sha256(V20R_CONTRACT),
            str(V19_MANIFEST): sha256(V19_MANIFEST),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _stable_seed(*values: object) -> int:
    encoded = ":".join(map(str, values)).encode()
    return int.from_bytes(hashlib.sha256(encoded).digest()[:8], "big")


def _errors(sequence: str, rate: float, rng: np.random.Generator) -> str:
    if rate <= 0:
        return sequence
    bases = np.asarray(list(sequence))
    for index in np.flatnonzero(rng.random(len(bases)) < rate):
        choices = [base for base in "ACGT" if base != bases[index]]
        bases[index] = rng.choice(choices)
    return "".join(bases)


def _simulate_pairs(
    sequence: str,
    coverage: float,
    error_rate: float,
    insert_mean: int,
    rng: np.random.Generator,
    prefix: str,
) -> list[PairObservation]:
    read_length = 150
    expected = coverage * len(sequence) / (2 * read_length)
    count = int(rng.poisson(expected))
    output = []
    for index in range(count):
        insert = int(np.clip(round(rng.normal(insert_mean, 30)), 2 * read_length, len(sequence)))
        start = int(rng.integers(0, len(sequence) - insert + 1))
        fragment = sequence[start : start + insert]
        r1 = _errors(fragment[:read_length], error_rate, rng)
        r2 = _errors(reverse_complement(fragment[-read_length:]), error_rate, rng)
        output.append(PairObservation(f"{prefix}:{index}", r1, r2, "I" * read_length, "I" * read_length))
    return output


def _broken_links(pairs: list[PairObservation]) -> list[PairObservation]:
    if len(pairs) < 2:
        return pairs[:]
    seconds = [row.r2 for row in pairs]
    return [PairObservation(row.pair_id, row.r1, seconds[(index + 1) % len(seconds)], row.q1, row.q2) for index, row in enumerate(pairs)]


def _edit_distance(left: str, right: str) -> int:
    previous = list(range(len(right) + 1))
    for i, a in enumerate(left, 1):
        current = [i]
        for j, b in enumerate(right, 1):
            current.append(min(current[-1] + 1, previous[j] + 1, previous[j - 1] + (a != b)))
        previous = current
    return previous[-1]


def _load_sequences(contract: dict) -> dict[str, str]:
    output = {}
    for row in contract["panel"]:
        path = Path(row["fasta_path"])
        if sha256(path) != row["fasta_sha256"]:
            raise RuntimeError(f"genome checksum drift: {row['accession']}")
        sequence = load_longest(path)
        if text_sha256(sequence) != row["longest_contig_sha256"]:
            raise RuntimeError(f"longest contig drift: {row['accession']}")
        output[row["accession"]] = sequence
    return output


def _truth_sequences(genome: dict, locus: dict, sequences: dict[str, str]) -> tuple[str, str]:
    local = sequences[genome["accession"]][locus["contig_start"] : locus["contig_start"] + LOCAL_LENGTH]
    donor = None
    if locus["context"] == "hgt_proxy":
        donor_sequence = sequences[locus["donor_accession"]]
        center = locus["contig_start"] + LOCAL_LENGTH // 2
        donor_start = 1000 + (center % (len(donor_sequence) - 2050))
        donor = donor_sequence[donor_start : donor_start + 50]
    alternate, _ = mutate(local, locus["context"], donor)
    if text_sha256(local) != locus["local_sha256"] or text_sha256(alternate) != locus["alternate_sha256"]:
        raise RuntimeError(f"locus truth drift: {locus['locus_id']}")
    return local, alternate


def _sphere_configs(contract: dict) -> list[SolverConfig]:
    grid = contract["parameters"]["sphere_grid"]
    return [
        SolverConfig(
            kmer=KMER,
            minimum_edge_count=1,
            beam_width=beam,
            minimum_fragments=fragments,
            minimum_score_margin=margin,
            use_pair_identity=True,
            maximum_path_edges=contract["parameters"]["maximum_path_edges"],
        )
        for beam, fragments, margin in product(grid["beam_width"], grid["minimum_fragments"], grid["minimum_score_margin"])
    ]


def _baseline_configs(contract: dict) -> list[SolverConfig]:
    grid = contract["parameters"]["de_novo_grid"]
    return [
        SolverConfig(
            kmer=KMER,
            minimum_edge_count=count,
            beam_width=beam,
            minimum_fragments=1,
            minimum_score_margin=0.0,
            use_pair_identity=False,
            maximum_path_edges=contract["parameters"]["maximum_path_edges"],
        )
        for count, beam in product(grid["minimum_edge_count"], grid["beam_width"])
    ]


def _config_id(config: SolverConfig) -> str:
    return f"k{config.kmer}_c{config.minimum_edge_count}_b{config.beam_width}_f{config.minimum_fragments}_m{config.minimum_score_margin:.2f}_p{int(config.use_pair_identity)}"


def _evaluate_result(result: dict, major: str, alternate: str, sample_type: str) -> dict:
    sequence = result.get("sequence")
    reported = sequence is not None
    alt_distance = _edit_distance(sequence, alternate) if reported else None
    major_distance = _edit_distance(sequence, major) if reported else None
    alt_identity = 1 - alt_distance / max(len(sequence), len(alternate)) if reported else None
    major_identity = 1 - major_distance / max(len(sequence), len(major)) if reported else None
    return {
        "reported": reported,
        "exact": bool(reported and sequence == alternate and sample_type == "two_strain"),
        "near_exact": bool(reported and alt_identity >= 0.99 and sample_type == "two_strain"),
        "alt_edit_distance": alt_distance,
        "alt_identity": alt_identity,
        "major_identity": major_identity,
        "chimera": bool(reported and max(alt_identity, major_identity) < 0.99),
        "false_alternate": bool(reported and sample_type == "no_target"),
        "abstain": not reported,
    }


def _cells(contract: dict, split: str, sequences: dict[str, str]):
    p = contract["parameters"]
    rows = [row for row in contract["panel"] if row["split"] == split]
    design = list(product(p["alternate_depths"], p["error_rates"], p["insert_means"], p["sample_types"], p["technical_seeds"]))
    rng = np.random.default_rng(_stable_seed(SEED, split, "run_order"))
    scheduled = []
    for genome in rows:
        for locus in genome["loci"]:
            for factors in design:
                scheduled.append((genome, locus, factors))
    for index in rng.permutation(len(scheduled)):
        genome, locus, (depth, error, insert, sample_type, technical_seed) = scheduled[int(index)]
        local, alternate = _truth_sequences(genome, locus, sequences)
        cell_rng = np.random.default_rng(_stable_seed(SEED, genome["accession"], locus["locus_id"], depth, error, insert, sample_type, technical_seed))
        pairs = _simulate_pairs(local, p["dominant_depth"], error, insert, cell_rng, "major")
        if sample_type == "two_strain":
            pairs += _simulate_pairs(alternate, depth, error, insert, cell_rng, "alternate")
        cell_rng.shuffle(pairs)
        yield {
            "accession": genome["accession"],
            "prior_category": genome["prior_category"],
            "locus_id": locus["locus_id"],
            "context": locus["context"],
            "depth": depth,
            "error_rate": error,
            "insert_mean": insert,
            "sample_type": sample_type,
            "technical_seed": technical_seed,
            "pairs": pairs,
            "entrance": locus["entry_node"],
            "exit": locus["exit_node"],
            "major_truth": local[260:360],
            "alternate_truth": alternate[260:360],
        }


def _observation(cell: dict, method: str, config: SolverConfig, pairs: list[PairObservation] | None = None) -> dict:
    started = time.perf_counter()
    result = reconstruct_secondary_path(pairs if pairs is not None else cell["pairs"], cell["entrance"], cell["exit"], config)
    elapsed = time.perf_counter() - started
    return {
        **{key: cell[key] for key in ("accession", "prior_category", "locus_id", "context", "depth", "error_rate", "insert_mean", "sample_type", "technical_seed")},
        "method": method,
        "config_id": _config_id(config),
        "result": result,
        "evaluation": _evaluate_result(result, cell["major_truth"], cell["alternate_truth"], cell["sample_type"]),
        "elapsed_seconds": elapsed,
        "read_pairs": len(cell["pairs"]),
    }


def _summary(observations: list[dict], method: str, config_id: str) -> dict:
    rows = [row for row in observations if row["method"] == method and row["config_id"] == config_id]
    positive = [row for row in rows if row["sample_type"] == "two_strain"]
    primary = [row for row in positive if row["depth"] >= 0.5]
    genomes = sorted({row["accession"] for row in rows})
    per_genome = {}
    for genome in genomes:
        group = [row for row in primary if row["accession"] == genome]
        one_x = [row for row in positive if row["accession"] == genome and row["depth"] == 1.0]
        per_genome[genome] = {
            "exact_rate_depth_ge_0_5": sum(row["evaluation"]["exact"] for row in group) / max(1, len(group)),
            "exact_rate_1x": sum(row["evaluation"]["exact"] for row in one_x) / max(1, len(one_x)),
        }
    reported = [row for row in rows if row["evaluation"]["reported"]]
    no_target = [row for row in rows if row["sample_type"] == "no_target"]
    low = [row for row in positive if row["depth"] == 0.1]
    return {
        "method": method,
        "config_id": config_id,
        "cells": len(rows),
        "per_genome": per_genome,
        "genome_macro_exact_depth_ge_0_5": float(np.mean([row["exact_rate_depth_ge_0_5"] for row in per_genome.values()])),
        "minimum_genome_exact_1x": min(row["exact_rate_1x"] for row in per_genome.values()),
        "chimera_rate_among_reports": sum(row["evaluation"]["chimera"] for row in reported) / max(1, len(reported)),
        "no_target_false_alternate_rate": sum(row["evaluation"]["false_alternate"] for row in no_target) / max(1, len(no_target)),
        "low_depth_correct_or_abstain": sum(row["evaluation"]["exact"] or row["evaluation"]["abstain"] for row in low) / max(1, len(low)),
        "report_rate": len(reported) / max(1, len(rows)),
        "mean_elapsed_ms": 1000 * sum(row["elapsed_seconds"] for row in rows) / max(1, len(rows)),
    }


def run_development() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21 contract changed")
    contract = json.loads(CONTRACT.read_text())
    sequences = _load_sequences(contract)
    sphere, baseline = _sphere_configs(contract), _baseline_configs(contract)
    observations = []
    for number, cell in enumerate(_cells(contract, "development", sequences), 1):
        observations.extend(_observation(cell, "sphere", config) for config in sphere)
        observations.extend(_observation(cell, "targeted_de_novo", config) for config in baseline)
        if number % 48 == 0:
            print(f"development cells {number}", flush=True)
    summaries = [_summary(observations, "sphere", _config_id(config)) for config in sphere]
    baseline_summaries = [_summary(observations, "targeted_de_novo", _config_id(config)) for config in baseline]
    def rank(row: dict, config: SolverConfig):
        return (row["genome_macro_exact_depth_ge_0_5"], -row["chimera_rate_among_reports"], row["low_depth_correct_or_abstain"], -config.minimum_fragments, -config.beam_width, -config.minimum_score_margin)
    selected_sphere = max(zip(summaries, sphere, strict=True), key=lambda item: rank(item[0], item[1]))
    selected_baseline = max(zip(baseline_summaries, baseline, strict=True), key=lambda item: rank(item[0], item[1]))
    payload = {
        "schema_version": 1,
        "status": "development_complete_heldout_untouched",
        "contract_sha256": sha256(CONTRACT),
        "observations": observations,
        "sphere_summaries": summaries,
        "baseline_summaries": baseline_summaries,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    selection = {
        "schema_version": 1,
        "status": "locked_before_heldout",
        "contract_sha256": sha256(CONTRACT),
        "development_sha256": sha256(DEVELOPMENT),
        "sphere": {"config": asdict(selected_sphere[1]), "summary": selected_sphere[0]},
        "targeted_de_novo": {"config": asdict(selected_baseline[1]), "summary": selected_baseline[0]},
    }
    SELECTION.write_text(json.dumps(selection, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"selection": str(SELECTION), "sphere": selection["sphere"]["summary"], "baseline": selection["targeted_de_novo"]["summary"]}, sort_keys=True))
    return payload


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def run_heldout() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21 contract changed")
    contract = json.loads(CONTRACT.read_text())
    selection = json.loads(SELECTION.read_text())
    if selection["contract_sha256"] != sha256(CONTRACT) or selection["development_sha256"] != sha256(DEVELOPMENT):
        raise RuntimeError("development selection integrity failed")
    sequences = _load_sequences(contract)
    sphere = SolverConfig(**selection["sphere"]["config"])
    baseline = SolverConfig(**selection["targeted_de_novo"]["config"])
    observations = []
    started = time.perf_counter()
    for number, cell in enumerate(_cells(contract, "heldout", sequences), 1):
        observations.append(_observation(cell, "sphere", sphere))
        observations.append(_observation(cell, "targeted_de_novo", baseline))
        observations.append(_observation(cell, "broken_link", sphere, _broken_links(cell["pairs"])))
        if number % 48 == 0:
            print(f"heldout cells {number}", flush=True)
    summaries = {
        method: _summary(observations, method, _config_id(sphere if method != "targeted_de_novo" else baseline))
        for method in ("sphere", "targeted_de_novo", "broken_link")
    }
    sphere_summary, baseline_summary, broken = summaries["sphere"], summaries["targeted_de_novo"], summaries["broken_link"]
    gates = {
        "heldout_noninferiority": sphere_summary["genome_macro_exact_depth_ge_0_5"] - baseline_summary["genome_macro_exact_depth_ge_0_5"] >= contract["gates"]["noninferiority_margin"],
        "each_genome_1x": sphere_summary["minimum_genome_exact_1x"] >= contract["gates"]["minimum_each_genome_exact_at_1x"],
        "chimera": sphere_summary["chimera_rate_among_reports"] <= contract["gates"]["maximum_chimera_rate"],
        "no_target": sphere_summary["no_target_false_alternate_rate"] <= contract["gates"]["maximum_no_target_false_alternate_rate"],
        "low_depth_correct_or_abstain": sphere_summary["low_depth_correct_or_abstain"] >= contract["gates"]["minimum_0_1x_correct_or_abstain"],
        "paired_not_worse": sphere_summary["genome_macro_exact_depth_ge_0_5"] >= broken["genome_macro_exact_depth_ge_0_5"],
        "observed_edges_only": all(row["result"].get("unsupported_edge_fraction", 0.0) == 0.0 for row in observations),
        "peak_rss": _peak_rss_gib() < contract["gates"]["peak_rss_gib_max"],
    }
    regression = subprocess.run([sys.executable, "-m", "unittest", "discover"], text=True, capture_output=True)
    v19 = subprocess.run([sys.executable, "kmer_sphere_v19_productionize.py", "--verify"], text=True, capture_output=True)
    gates["full_regression"] = regression.returncode == 0
    gates["v19_unchanged"] = v19.returncode == 0
    payload = {
        "schema_version": 1,
        "status": "complete",
        "issue": ISSUE,
        "contract_sha256": sha256(CONTRACT),
        "selection_sha256": sha256(SELECTION),
        "summaries": summaries,
        "observations": observations,
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gib": _peak_rss_gib()},
        "gates": {key: {"pass": bool(value)} for key, value in gates.items()},
        "all_pass": all(gates.values()),
        "superiority_supported": all(
            sphere_summary["per_genome"][genome]["exact_rate_depth_ge_0_5"]
            > baseline_summary["per_genome"][genome]["exact_rate_depth_ge_0_5"]
            for genome in sphere_summary["per_genome"]
        ),
        "regression": {"returncode": regression.returncode, "stderr_tail": regression.stderr[-2000:]},
        "v19_verification": {"returncode": v19.returncode, "stdout": v19.stdout},
    }
    HELDOUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    _plot(payload)
    print(json.dumps({"all_pass": payload["all_pass"], "summaries": summaries, "gates": payload["gates"]}, sort_keys=True))
    return payload


def _plot(payload: dict) -> None:
    methods = ["sphere", "targeted_de_novo", "broken_link"]
    labels = ["sphere", "de novo", "broken links"]
    summaries = payload["summaries"]
    figure, axes = plt.subplots(1, 3, figsize=(12, 4))
    axes[0].bar(labels, [summaries[m]["genome_macro_exact_depth_ge_0_5"] for m in methods], color=["#4c78a8", "#f28e2b", "#999999"])
    axes[0].set(ylim=(0, 1), ylabel="genome-macro exact recovery", title="Depth >= 0.5x")
    axes[1].bar(labels, [summaries[m]["chimera_rate_among_reports"] for m in methods], color=["#4c78a8", "#f28e2b", "#999999"])
    axes[1].set(ylim=(0, 1), ylabel="fraction", title="Chimera among reports")
    genomes = list(summaries["sphere"]["per_genome"])
    x = np.arange(len(genomes))
    axes[2].bar(x - 0.18, [summaries["sphere"]["per_genome"][g]["exact_rate_1x"] for g in genomes], 0.36, label="sphere")
    axes[2].bar(x + 0.18, [summaries["targeted_de_novo"]["per_genome"][g]["exact_rate_1x"] for g in genomes], 0.36, label="de novo")
    axes[2].set(xticks=x, xticklabels=genomes, ylim=(0, 1), title="1x by heldout genome")
    axes[2].tick_params(axis="x", rotation=35)
    axes[2].legend()
    figure.suptitle("V21 local entrance-to-exit reconstruction")
    figure.tight_layout()
    figure.savefig(FIGURE, dpi=180)
    plt.close(figure)


def run_observability_diagnostic() -> dict:
    """Post-hoc decomposition: was every true alternate edge observed at all?"""
    primary = json.loads(HELDOUT.read_text())
    if primary.get("all_pass"):
        raise RuntimeError("diagnostic is reserved for the failed heldout result")
    contract = json.loads(CONTRACT.read_text())
    sequences = _load_sequences(contract)
    sphere_rows = {
        (
            row["accession"], row["locus_id"], row["depth"], row["error_rate"],
            row["insert_mean"], row["sample_type"], row["technical_seed"],
        ): row
        for row in primary["observations"]
        if row["method"] == "sphere"
    }
    rows = []
    for cell in _cells(contract, "heldout", sequences):
        if cell["sample_type"] != "two_strain":
            continue
        observed = set()
        for pair in cell["pairs"]:
            for sequence in (pair.r1, pair.r2):
                for oriented in (sequence, reverse_complement(sequence)):
                    observed.update(
                        oriented[start : start + KMER]
                        for start in range(len(oriented) - KMER + 1)
                        if set(oriented[start : start + KMER]) <= set("ACGT")
                    )
        truth = cell["alternate_truth"]
        truth_edges = [truth[start : start + KMER] for start in range(len(truth) - KMER + 1)]
        fraction = sum(edge in observed for edge in truth_edges) / len(truth_edges)
        key = (
            cell["accession"], cell["locus_id"], cell["depth"], cell["error_rate"],
            cell["insert_mean"], cell["sample_type"], cell["technical_seed"],
        )
        rows.append(
            {
                "accession": cell["accession"],
                "context": cell["context"],
                "depth": cell["depth"],
                "error_rate": cell["error_rate"],
                "insert_mean": cell["insert_mean"],
                "technical_seed": cell["technical_seed"],
                "truth_edge_observable_fraction": fraction,
                "all_truth_edges_observed": fraction == 1.0,
                "sphere_exact": sphere_rows[key]["evaluation"]["exact"],
            }
        )
    by_depth = {}
    for depth in contract["parameters"]["alternate_depths"]:
        group = [row for row in rows if row["depth"] == depth]
        observable = [row for row in group if row["all_truth_edges_observed"]]
        by_depth[str(depth)] = {
            "cells": len(group),
            "mean_truth_edge_observable_fraction": float(np.mean([row["truth_edge_observable_fraction"] for row in group])),
            "complete_truth_path_observable_rate": len(observable) / len(group),
            "sphere_exact_rate": sum(row["sphere_exact"] for row in group) / len(group),
            "sphere_exact_given_complete_observability": sum(row["sphere_exact"] for row in observable) / max(1, len(observable)),
        }
    payload = {
        "schema_version": 1,
        "status": "post_hoc_after_failed_heldout",
        "primary_heldout_sha256": sha256(HELDOUT),
        "changes_primary_gates": False,
        "question": "whether all truth path edges were present in the read multiset",
        "by_depth": by_depth,
        "rows": rows,
        "interpretation_boundary": "missing truth edges are an information ceiling; observed-but-unrecovered paths are a solver/graph-ranking gap",
    }
    DIAGNOSTIC.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload["by_depth"], sort_keys=True))
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--development", action="store_true")
    parser.add_argument("--heldout", action="store_true")
    parser.add_argument("--observability-diagnostic", action="store_true")
    args = parser.parse_args()
    if sum((args.prepare_contract, args.development, args.heldout, args.observability_diagnostic)) != 1:
        parser.error("choose exactly one stage")
    if args.prepare_contract:
        payload = prepare_contract()
        print(json.dumps({"contract": str(CONTRACT), "genomes": len(payload["panel"]), "loci": sum(len(row["loci"]) for row in payload["panel"])}, sort_keys=True))
    elif args.development:
        run_development()
    elif args.heldout:
        run_heldout()
    else:
        run_observability_diagnostic()


if __name__ == "__main__":
    main()
