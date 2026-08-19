"""Run the one-time frozen V21g genome-disjoint heldout qualification."""

from __future__ import annotations

import hashlib
import itertools
import json
import resource
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from Bio import SeqIO

from helixatlas_path import (
    FactorSetConfig,
    PairObservation,
    SolverConfig,
    generate_candidate_paths,
    observability,
    score_secondary_candidates,
    simulate_pairs,
)
from kmer_sphere_v21b_observable_benchmark import (
    load_longest,
    mutate,
    sha256,
    text_sha256,
)
from kmer_sphere_v21c_repeat_remediation import _truth
from kmer_sphere_v21f4q_fresh_validation import _heterogeneous_chimeras
from kmer_sphere_v21f6h_implicit_witness import _run_arm as _long_arm
from pilot import reverse_complement
import kmer_sphere_v21f3_pair_constraints as f3


CONTRACT = Path("results/kmer_sphere_v21g_heldout_qualification_contract.json")
RESULT = Path("results/kmer_sphere_v21g_heldout_qualification.json")
V21B = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21F3 = Path("results/kmer_sphere_v21f3_pair_constraint_contract.json")


def _stable_seed(*values: object) -> int:
    encoded = ":".join(map(str, values)).encode("utf-8")
    return int.from_bytes(hashlib.sha256(encoded).digest()[:8], "big")


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _load_reserved(source: dict, authorized: set[str]) -> tuple[list[dict], dict[str, str]]:
    panel = [
        row for row in source["panel"]
        if row["split"] == "reserved_heldout" and row["accession"] in authorized
    ]
    if {row["accession"] for row in panel} != authorized:
        raise RuntimeError("heldout authorization does not match the frozen panel")
    sequences = {}
    for row in panel:
        path = Path(row["fasta_path"])
        if sha256(path) != row["fasta_sha256"]:
            raise RuntimeError(f"FASTA drift: {row['accession']}")
        sequence = load_longest(path)
        if text_sha256(sequence) != row["longest_contig_sha256"]:
            raise RuntimeError(f"contig drift: {row['accession']}")
        sequences[row["accession"]] = sequence
    return panel, sequences


def _simulate(
    local: str,
    alternate: str | None,
    depth: float,
    error_rate: float,
    insert_mean: float,
    insert_sd: float,
    read_length: int,
    rng: np.random.Generator,
) -> list[PairObservation]:
    fragments = simulate_pairs(
        local, 10.0, error_rate, insert_mean, insert_sd, rng,
        "major", source="major", read_length=read_length,
    )
    if alternate is not None:
        fragments += simulate_pairs(
            alternate, depth, error_rate, insert_mean, insert_sd, rng,
            "alternate", source="alternate", read_length=read_length,
        )
    rng.shuffle(fragments)
    return [row.observation for row in fragments]


def _short_cells(contract: dict, source: dict, panel: list[dict], sequences: dict[str, str]) -> list[dict]:
    design = contract["design"]["short"]
    scheduled = list(itertools.product(
        panel,
        (None,),
        design["sample_types"],
        design["technical_seeds"],
    ))
    expanded = []
    for genome, _, sample_type, technical_seed in scheduled:
        for locus in genome["loci"]:
            expanded.append((genome, locus, sample_type, technical_seed))
    rng = np.random.default_rng(_stable_seed(contract["seed"], "short-order"))
    output = []
    for selected in rng.permutation(len(expanded)):
        genome, locus, sample_type, technical_seed = expanded[int(selected)]
        local, alternate, truth = _truth(genome, locus, sequences, source)
        cell_rng = np.random.default_rng(_stable_seed(
            contract["seed"], genome["accession"], locus["locus_id"],
            "short", sample_type, technical_seed,
        ))
        pairs = _simulate(
            local,
            alternate if sample_type == "two_strain" else None,
            design["alternate_depth"], design["error_rate"],
            design["insert_mean"], design["insert_sd"],
            design["read_length"], cell_rng,
        )
        output.append({
            "cell_id": ":".join((
                genome["accession"], locus["locus_id"], "short",
                sample_type, str(technical_seed),
            )),
            "accession": genome["accession"],
            "locus_id": locus["locus_id"],
            "context": locus["context"],
            "sample_type": sample_type,
            "technical_seed": technical_seed,
            "pairs": pairs,
            "entrance": locus["entrance_node"],
            "exit": locus["exit_node"],
            "truth_path": truth,
            "major_path": local[250:350],
            "observability": observability(pairs, truth, 21),
            "insert_mean": design["insert_mean"],
            "insert_sd": design["insert_sd"],
        })
    return output


def _short_call(cell: dict, f3_contract: dict, weight: float) -> dict:
    started = time.perf_counter()
    config = f3._config(f3_contract, weight, cell, "short")
    candidate_set = generate_candidate_paths(
        cell["pairs"], cell["entrance"], cell["exit"], config
    )
    result = score_secondary_candidates(candidate_set, config)
    sequence = result.get("sequence")
    return {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "locus_id": cell["locus_id"],
        "context": cell["context"],
        "sample_type": cell["sample_type"],
        "technical_seed": cell["technical_seed"],
        "all_truth_edges_observed": cell["observability"]["all_truth_edges_observed"],
        "truth_edge_observable_fraction": cell["observability"]["truth_edge_observable_fraction"],
        "reported": sequence is not None,
        "exact": bool(sequence == cell["truth_path"] and cell["sample_type"] == "two_strain"),
        "false_target": bool(sequence == cell["truth_path"] and cell["sample_type"] != "two_strain"),
        "reported_sequence_sha256": text_sha256(sequence) if sequence else None,
        "candidate_count": result.get("candidate_count", 0),
        "status": result.get("status"),
        "elapsed_seconds": time.perf_counter() - started,
    }


def _outside_cells(contract: dict, source: dict, panel: list[dict], sequences: dict[str, str]) -> list[dict]:
    design = contract["design"]["nearest_outside"]
    output = []
    translation = str.maketrans("ACGT", "GTAC")
    for genome in panel:
        locus = next(row for row in genome["loci"] if row["context"] == "substitution")
        local, target, truth = _truth(genome, locus, sequences, source)
        decoy = local[:285] + local[285:315].translate(translation) + local[315:]
        if decoy == target:
            raise RuntimeError("nearest-outside decoy collapsed to target")
        rng = np.random.default_rng(_stable_seed(
            contract["seed"], genome["accession"], "nearest-outside",
            design["technical_seed"],
        ))
        pairs = _simulate(
            local, decoy, design["alternate_depth"], design["error_rate"],
            design["insert_mean"], design["insert_sd"], design["read_length"], rng,
        )
        output.append({
            "cell_id": f"{genome['accession']}:nearest-outside:{design['technical_seed']}",
            "accession": genome["accession"],
            "locus_id": locus["locus_id"],
            "context": "nearest_outside",
            "sample_type": "nearest_outside",
            "technical_seed": design["technical_seed"],
            "pairs": pairs,
            "entrance": locus["entrance_node"],
            "exit": locus["exit_node"],
            "truth_path": truth,
            "decoy_path": decoy[250:350],
            "major_path": local[250:350],
            "observability": observability(pairs, truth, 21),
            "insert_mean": design["insert_mean"],
            "insert_sd": design["insert_sd"],
        })
    return output


def _long_cells(contract: dict, source: dict, panel: list[dict], sequences: dict[str, str]) -> list[dict]:
    design = contract["design"]["long"]
    expanded = []
    for genome in panel:
        for locus in genome["loci"]:
            for geometry in design["library_geometries"]:
                for sample_type in design["sample_types"]:
                    expanded.append((genome, locus, geometry, sample_type))
    rng = np.random.default_rng(_stable_seed(contract["seed"], "long-order"))
    output = []
    for selected in rng.permutation(len(expanded)):
        genome, locus, geometry, sample_type = expanded[int(selected)]
        local, alternate, _ = _truth(genome, locus, sequences, source)
        cell_rng = np.random.default_rng(_stable_seed(
            contract["seed"], genome["accession"], locus["locus_id"],
            geometry["geometry"], sample_type, design["technical_seed"],
        ))
        pairs = _simulate(
            local,
            alternate if sample_type == "two_strain" else None,
            design["alternate_depth"], design["error_rate"],
            geometry["insert_mean"], geometry["insert_sd"],
            design["read_length"], cell_rng,
        )
        output.append({
            "cell_id": ":".join((
                genome["accession"], locus["locus_id"], geometry["geometry"],
                sample_type, str(design["technical_seed"]),
            )),
            "accession": genome["accession"],
            "locus_id": locus["locus_id"],
            "context": locus["context"],
            "geometry": geometry["geometry"],
            "sample_type": sample_type,
            "technical_seed": design["technical_seed"],
            "pairs": pairs,
            "insert_mean": geometry["insert_mean"],
            "insert_sd": geometry["insert_sd"],
            "truth": alternate[120:480] if sample_type == "two_strain" else None,
            "local": local,
        })
    return output


def _macro_rate(rows: list[dict], field: str) -> float:
    grouped: dict[str, list[bool]] = defaultdict(list)
    for row in rows:
        grouped[row["accession"]].append(bool(row[field]))
    if not grouped:
        return 0.0
    return float(np.mean([np.mean(values) for values in grouped.values()]))


def _paired_cluster_permutation(correct: list[dict], broken: list[dict]) -> dict:
    correct_by_id = {row["cell_id"]: row for row in correct}
    broken_by_id = {row["cell_id"]: row for row in broken}
    grouped: dict[str, list[float]] = defaultdict(list)
    for cell_id in sorted(set(correct_by_id) & set(broken_by_id)):
        first, second = correct_by_id[cell_id], broken_by_id[cell_id]
        grouped[first["accession"]].append(
            float(first["recovered"]) - float(second["recovered"])
        )
    genome_differences = {
        accession: float(np.mean(values)) for accession, values in sorted(grouped.items())
    }
    observed = float(np.mean(list(genome_differences.values()))) if genome_differences else 0.0
    values = list(genome_differences.values())
    permutations = [
        float(np.mean([sign * value for sign, value in zip(signs, values, strict=True)]))
        for signs in itertools.product((-1.0, 1.0), repeat=len(values))
    ]
    p_value = sum(value >= observed - 1e-12 for value in permutations) / max(1, len(permutations))
    return {
        "genome_differences": genome_differences,
        "observed_genome_macro_difference": observed,
        "one_sided_exact_cluster_sign_flip_p": p_value,
        "permutation_count": len(permutations),
    }


def _fastq_text(pairs: list[PairObservation], mate: int) -> str:
    rows = []
    for pair in pairs:
        sequence = pair.r1 if mate == 1 else pair.r2
        quality = pair.q1 if mate == 1 else pair.q2
        rows.extend((f"@{pair.pair_id}/{mate}", sequence, "+", quality))
    return "\n".join(rows) + "\n"


def _assembler_call(cell: dict, assembler: dict) -> dict:
    started = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="helixatlas-v21g-megahit-") as directory:
        root = Path(directory)
        r1, r2, output = root / "r1.fastq", root / "r2.fastq", root / "assembly"
        r1.write_text(_fastq_text(cell["pairs"], 1))
        r2.write_text(_fastq_text(cell["pairs"], 2))
        command = [
            assembler["executable"], "-1", str(r1), "-2", str(r2),
            "-o", str(output), "--min-count", "1", "--min-contig-len", "80",
            "--k-list", "21,41,61,81,101,121,141", "-t", "1",
        ]
        try:
            completed = subprocess.run(
                command, capture_output=True, text=True,
                timeout=assembler["timeout_seconds"], check=False,
            )
            returncode = completed.returncode
            stderr = completed.stderr
        except subprocess.TimeoutExpired as failure:
            returncode = 124
            stderr = (failure.stderr or "") if isinstance(failure.stderr, str) else ""
        contigs = []
        contig_path = output / "final.contigs.fa"
        if returncode == 0 and contig_path.exists():
            contigs = [str(row.seq).upper() for row in SeqIO.parse(contig_path, "fasta")]
    truth = cell["truth_path"]
    major = cell["major_path"]
    truth_contained = any(truth in row or reverse_complement(truth) in row for row in contigs)
    major_contained = any(major in row or reverse_complement(major) in row for row in contigs)
    return {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "context": cell["context"],
        "sample_type": cell["sample_type"],
        "technical_seed": cell["technical_seed"],
        "returncode": returncode,
        "contig_count": len(contigs),
        "truth_contained": truth_contained if cell["sample_type"] == "two_strain" else None,
        "false_target": truth_contained if cell["sample_type"] != "two_strain" else None,
        "major_contained": major_contained,
        "elapsed_seconds": time.perf_counter() - started,
        "stderr_sha256": hashlib.sha256(stderr.encode()).hexdigest(),
    }


def _compact_long(row: dict) -> dict:
    return {key: value for key, value in row.items() if key != "truth"}


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"frozen source drift: {name}")
    assembler = contract["mature_assembler"]
    if sha256(Path(assembler["executable"])) != assembler["executable_sha256"]:
        raise RuntimeError("mature assembler executable drift")
    source = json.loads(V21B.read_text())
    authorized = set(contract["heldout_accessions"])
    panel, sequences = _load_reserved(source, authorized)
    f3_contract = json.loads(V21F3.read_text())

    short_cells = _short_cells(contract, source, panel, sequences)
    short_rows = []
    for index, cell in enumerate(short_cells, 1):
        short_rows.append(_short_call(cell, f3_contract, contract["caller"]["short_pair_geometry_weight"]))
        if index % 18 == 0:
            print(f"V21g short {index}/{len(short_cells)}", flush=True)

    outside_cells = _outside_cells(contract, source, panel, sequences)
    outside_rows = []
    for cell in outside_cells:
        row = _short_call(cell, f3_contract, contract["caller"]["short_pair_geometry_weight"])
        row["decoy_exact"] = row["reported_sequence_sha256"] == text_sha256(cell["decoy_path"])
        outside_rows.append(row)

    assembler_seed = contract["design"]["assembler"]["technical_seed"]
    assembler_cells = [cell for cell in short_cells if cell["technical_seed"] == assembler_seed]
    assembler_rows = []
    for index, cell in enumerate(assembler_cells, 1):
        assembler_rows.append(_assembler_call(cell, assembler))
        print(f"V21g MEGAHIT {index}/{len(assembler_cells)}", flush=True)

    long_cells = _long_cells(contract, source, panel, sequences)
    long_rows = []
    for index, cell in enumerate(long_cells, 1):
        for arm in ("correct", "broken"):
            row = _long_arm(cell, cell["local"], cell["truth"], arm, contract)
            row["geometry"] = cell["geometry"]
            if cell["sample_type"] == "two_strain":
                row["recovered"] = bool(row["h1_emitted"] and row["truth_accepted"])
            long_rows.append(row)
        if index % 12 == 0:
            print(f"V21g long {index}/{len(long_cells)}", flush=True)

    chimera_rows = []
    chimera_rng = np.random.default_rng(_stable_seed(contract["seed"], "chimera"))
    for cell in long_cells:
        if cell["geometry"] != "gapped_narrow" or cell["sample_type"] != "no_target":
            continue
        transformed = {**cell, "pairs": _heterogeneous_chimeras(cell["pairs"], chimera_rng)}
        row = _long_arm(transformed, transformed["local"], None, "correct", contract)
        row["geometry"] = "gapped_narrow_chimera"
        chimera_rows.append(row)

    short_positive = [row for row in short_rows if row["sample_type"] == "two_strain"]
    short_complete = [row for row in short_positive if row["all_truth_edges_observed"]]
    short_no_target = [row for row in short_rows if row["sample_type"] == "no_target"]
    per_genome = {
        accession: {
            "complete_cells": len(group := [row for row in short_complete if row["accession"] == accession]),
            "complete_exact_rate": sum(row["exact"] for row in group) / max(1, len(group)),
            "natural_cells": len(natural := [row for row in short_positive if row["accession"] == accession]),
            "natural_exact_rate": sum(row["exact"] for row in natural) / max(1, len(natural)),
        }
        for accession in sorted(authorized)
    }
    short_contexts = {
        context: {
            "complete_cells": len(group := [row for row in short_complete if row["context"] == context]),
            "genome_macro_exact_rate": _macro_rate(group, "exact"),
        }
        for context in contract["design"]["short"]["contexts"]
    }
    short_summary = {
        "complete_cells": len(short_complete),
        "complete_genome_macro_exact_rate": _macro_rate(short_complete, "exact"),
        "natural_cells": len(short_positive),
        "natural_genome_macro_exact_rate": _macro_rate(short_positive, "exact"),
        "minimum_per_genome_complete_exact_rate": min(row["complete_exact_rate"] for row in per_genome.values()),
        "no_target_cells": len(short_no_target),
        "no_target_false_alternate_rate": _macro_rate(short_no_target, "reported"),
        "contexts": short_contexts,
        "per_genome": per_genome,
        "nearest_outside_cells": len(outside_rows),
        "nearest_outside_false_target_rate": _macro_rate(outside_rows, "false_target"),
        "nearest_outside_decoy_exact_rate": _macro_rate(outside_rows, "decoy_exact"),
    }

    narrow_correct = [row for row in long_rows if row["geometry"] == "gapped_narrow" and row["arm"] == "correct" and row["sample_type"] == "two_strain"]
    narrow_broken = [row for row in long_rows if row["geometry"] == "gapped_narrow" and row["arm"] == "broken" and row["sample_type"] == "two_strain"]
    pairing_test = _paired_cluster_permutation(narrow_correct, narrow_broken)
    context_pairing = {}
    for context in contract["design"]["long"]["contexts"]:
        correct = [row for row in narrow_correct if row["context"] == context]
        broken = [row for row in narrow_broken if row["context"] == context]
        context_pairing[context] = {
            "correct_recovery": _macro_rate(correct, "recovered"),
            "broken_recovery": _macro_rate(broken, "recovered"),
            "delta": _macro_rate(correct, "recovered") - _macro_rate(broken, "recovered"),
        }
    wide_correct = [row for row in long_rows if row["geometry"] == "gapped_wide" and row["arm"] == "correct" and row["sample_type"] == "two_strain"]
    wide_broken = [row for row in long_rows if row["geometry"] == "gapped_wide" and row["arm"] == "broken" and row["sample_type"] == "two_strain"]
    long_no_target = [row for row in long_rows if row["arm"] == "correct" and row["sample_type"] == "no_target"]
    long_summary = {
        "narrow_correct_genome_macro_recovery": _macro_rate(narrow_correct, "recovered"),
        "narrow_broken_genome_macro_recovery": _macro_rate(narrow_broken, "recovered"),
        "narrow_pairing_gain": _macro_rate(narrow_correct, "recovered") - _macro_rate(narrow_broken, "recovered"),
        "narrow_pairing_test": pairing_test,
        "context_pairing": context_pairing,
        "wide_correct_genome_macro_recovery": _macro_rate(wide_correct, "recovered"),
        "wide_broken_genome_macro_recovery": _macro_rate(wide_broken, "recovered"),
        "wide_pairing_gain": _macro_rate(wide_correct, "recovered") - _macro_rate(wide_broken, "recovered"),
        "no_target_h1_rate": _macro_rate(long_no_target, "h1_emitted"),
        "chimera_h1_rate": _macro_rate(chimera_rows, "h1_emitted"),
        "resource_bound": sum(row["resource_bound"] for row in long_rows + chimera_rows),
        "rank_pruning": sum(row["rank_pruning_used"] for row in long_rows + chimera_rows),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in long_rows + chimera_rows),
        "source_reuse_violations": sum(row["source_reuse_violations"] for row in long_rows + chimera_rows),
        "incorrect_exact": sum(row["exact_sequence_emitted"] and row["exact_is_truth"] is not True for row in long_rows if row["sample_type"] == "two_strain"),
        "maximum_caller_cell_seconds": max([row["elapsed_seconds"] for row in short_rows + outside_rows + long_rows + chimera_rows]),
        "status_counts": dict(sorted(Counter(row["witness_status"] or row["proposal_status"] for row in long_rows).items())),
    }

    assembler_positive = [row for row in assembler_rows if row["sample_type"] == "two_strain"]
    assembler_no_target = [row for row in assembler_rows if row["sample_type"] == "no_target"]
    assembler_summary = {
        "version": assembler["version"],
        "cells": len(assembler_rows),
        "successful_cells": sum(row["returncode"] == 0 for row in assembler_rows),
        "positive_truth_contained_rate": _macro_rate(assembler_positive, "truth_contained"),
        "no_target_false_target_rate": _macro_rate(assembler_no_target, "false_target"),
        "mean_seconds": float(np.mean([row["elapsed_seconds"] for row in assembler_rows])),
        "maximum_seconds": max(row["elapsed_seconds"] for row in assembler_rows),
    }

    first_short = next(row for row in short_cells if row["sample_type"] == "two_strain")
    replay_short_a = _short_call(first_short, f3_contract, contract["caller"]["short_pair_geometry_weight"])
    replay_short_b = _short_call(first_short, f3_contract, contract["caller"]["short_pair_geometry_weight"])
    short_keys = ("reported", "exact", "reported_sequence_sha256", "candidate_count", "status")
    deterministic_short = all(replay_short_a[key] == replay_short_b[key] for key in short_keys)
    first_long = next(row for row in long_cells if row["geometry"] == "gapped_narrow" and row["sample_type"] == "two_strain")
    replay_long_a = _long_arm(first_long, first_long["local"], first_long["truth"], "correct", contract)
    replay_long_b = _long_arm(first_long, first_long["local"], first_long["truth"], "correct", contract)
    long_keys = ("proposal_status", "proposal_factor_count", "witness_status", "witness_count", "h1_emitted", "truth_accepted", "exact_sequence_emitted")
    deterministic_long = all(replay_long_a[key] == replay_long_b[key] for key in long_keys)

    peak_rss = _peak_rss_gib()
    gates = contract["gates"]
    checks = {
        "complete_observability_exact": short_summary["complete_genome_macro_exact_rate"] >= gates["minimum_complete_genome_macro_exact"],
        "nonzero_per_genome": short_summary["minimum_per_genome_complete_exact_rate"] > gates["minimum_per_genome_complete_exact_rate_exclusive"],
        "context_floors": all(short_contexts[name]["genome_macro_exact_rate"] >= floor for name, floor in gates["minimum_context_complete_exact"].items()),
        "short_no_target": short_summary["no_target_false_alternate_rate"] <= gates["maximum_short_no_target_false_alternate"],
        "nearest_outside": short_summary["nearest_outside_false_target_rate"] <= gates["maximum_nearest_outside_false_target"],
        "long_correct_recovery": long_summary["narrow_correct_genome_macro_recovery"] >= gates["minimum_long_correct_recovery"],
        "long_practical_pairing_gain": long_summary["narrow_pairing_gain"] >= gates["minimum_long_pairing_gain"],
        "long_pairing_significance": pairing_test["one_sided_exact_cluster_sign_flip_p"] <= gates["maximum_pairing_p_value"],
        "long_context_nonregression": min(row["delta"] for row in context_pairing.values()) >= gates["minimum_context_pairing_delta"],
        "fragment_gap_nonregression": long_summary["wide_pairing_gain"] >= gates["minimum_fragment_gap_pairing_delta"],
        "long_no_target": long_summary["no_target_h1_rate"] <= gates["maximum_long_no_target_h1"],
        "chimera": long_summary["chimera_h1_rate"] <= gates["maximum_chimera_h1"],
        "no_incorrect_exact": long_summary["incorrect_exact"] == 0,
        "no_resource_bound": long_summary["resource_bound"] == 0,
        "no_rank_pruning": long_summary["rank_pruning"] == 0,
        "zero_reference_candidates": long_summary["reference_candidate_count"] == 0,
        "no_source_reuse": long_summary["source_reuse_violations"] == 0,
        "caller_runtime": long_summary["maximum_caller_cell_seconds"] <= gates["maximum_caller_cell_seconds"],
        "rss": peak_rss <= gates["maximum_peak_rss_gib"],
        "deterministic": deterministic_short and deterministic_long,
        "assembler_completed": assembler_summary["successful_cells"] == assembler_summary["cells"],
    }
    compact_long = [_compact_long(row) for row in long_rows]
    payload = {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "issue": contract["issue"],
        "status": "one_time_reserved_heldout_complete",
        "contract_sha256": sha256(CONTRACT),
        "heldout_opened": True,
        "threshold_repair_performed": False,
        "passed": all(checks.values()),
        "decision": "unblock_v22" if all(checks.values()) else "retain_v19_and_keep_v22_blocked",
        "checks": checks,
        "short_summary": short_summary,
        "long_summary": long_summary,
        "assembler_summary": assembler_summary,
        "peak_rss_gib": peak_rss,
        "deterministic_replay": {"short": deterministic_short, "long": deterministic_long},
        "row_counts": {
            "short": len(short_rows), "nearest_outside": len(outside_rows),
            "long": len(long_rows), "chimera": len(chimera_rows),
            "assembler": len(assembler_rows),
        },
        "rows_sha256": {
            "short": hashlib.sha256(json.dumps(short_rows, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
            "nearest_outside": hashlib.sha256(json.dumps(outside_rows, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
            "long": hashlib.sha256(json.dumps(compact_long, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
            "chimera": hashlib.sha256(json.dumps(chimera_rows, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
            "assembler": hashlib.sha256(json.dumps(assembler_rows, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
        },
        "rows": {
            "short": short_rows,
            "nearest_outside": outside_rows,
            "long": compact_long,
            "chimera": chimera_rows,
            "assembler": assembler_rows,
        },
    }
    return payload


if __name__ == "__main__":
    result = run()
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    RESULT.write_text(encoded)
    print(encoded, end="")
