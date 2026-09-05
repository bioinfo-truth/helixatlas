"""V23 weighted sphere — third blind panel (§8.5).

For each genome in the frozen blind3 source contract, builds the weighted sphere
from simulated reads over its natural repeat locus and checks the frozen gates
(prereg: docs/v23-weighted-sphere-blind3-preregistration.md): copy number = 2 via
flow ratio with commit at posterior probability mass >= 0.95, lazy-lift placement
into both copies, lone-read abstention, and linear graph size.

``qualification_claimed`` is ``False`` — mechanism-level blind, not production
qualification.
"""

from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

import numpy as np

from helixatlas_path.lazy_lift import LazyOccurrenceLift
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_v23_weighted_blind.json")
SOURCE_CONTRACT = Path("results/kmer_sphere_v23_blind3_source_contract.json")

KMER = 20
READ_LENGTH = 100
INSERT = 210
DEPTH = 32
SEEDS = 5
COMMIT_MASS = 0.95


def _load_contigs(fasta_path: str) -> list[str]:
    seqs: list[str] = []
    name = None
    buf: list[str] = []
    with gzip.open(fasta_path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs.append("".join(buf))
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        seqs.append("".join(buf))
    return seqs


def _simulate(context: str, rng) -> WeightedSphere:
    g = WeightedSphere(k=KMER)
    for _ in range(max(1, DEPTH * len(context) // READ_LENGTH)):
        s = int(rng.integers(0, len(context) - READ_LENGTH + 1))
        read = context[s : s + READ_LENGTH]
        g.add_walk([read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)])
    for _ in range(max(0, DEPTH * len(context) // INSERT)):
        s = int(rng.integers(0, len(context) - INSERT + 1))
        g.add_paired_link(context[s : s + KMER], context[s + 110 : s + 110 + KMER])
    return g


def _flow_ratio(graph: WeightedSphere, repeat, reference) -> float:
    ref = float(np.mean([graph.weight[k] for k in reference]))
    rep = float(np.mean([graph.weight[k] for k in repeat]))
    return rep / ref if ref else float("nan")


def _soft_copy_posterior(ratio: float, std: float) -> dict:
    candidates = (1, 2, 3)
    if not math.isfinite(ratio) or not math.isfinite(std) or std <= 0:
        return {"top": None, "mass": 0.0}
    logits = [-((ratio - m) ** 2) / (2 * std * std) for m in candidates]
    mx = max(logits)
    weights = [math.exp(z - mx) for z in logits]
    masses = {m: w / sum(weights) for m, w in zip(candidates, weights)}
    top = max(masses, key=masses.get)
    return {"top": top, "mass": masses[top]}


def _run_genome(entry: dict) -> dict:
    accession = entry["accession"]
    locus = entry["locus"]
    contigs = _load_contigs(entry["fasta_path"])
    contig = contigs[locus["contig_index"]]
    cs = locus["context_start"]
    cl = locus["context_length"]
    context = contig[cs : cs + cl]
    rlen = locus["repeat_length"]
    c1 = locus["copy1_start"] - cs
    c2 = locus["copy2_start"] - cs
    X = context[c1 : c1 + rlen]
    exact = context[c2 : c2 + rlen] == X

    local_mult: dict[str, int] = {}
    for i in range(len(context) - KMER + 1):
        kmer = context[i : i + KMER]
        local_mult[kmer] = local_mult.get(kmer, 0) + 1
    spacer = context[c1 + rlen : c2]
    # reference = unique (1x) k-mers in the uniformly-covered interior of the
    # CONTEXT (position in [read_length - kmer, len(context) - read_length]),
    # NOT the interior of the spacer (amendment 1).
    reference = {
        context[p : p + KMER]
        for p in range(READ_LENGTH - KMER, len(context) - READ_LENGTH + 1)
        if local_mult[context[p : p + KMER]] == 1
    }
    repeat = {X[i : i + KMER] for i in range(rlen - KMER + 1) if local_mult[X[i : i + KMER]] == 2}

    ratios = []
    for seed in range(SEEDS):
        g = _simulate(context, np.random.default_rng(3000 + seed))
        ratios.append(_flow_ratio(g, repeat, reference))
    mean_r = float(np.mean(ratios))
    std_r = float(np.std(ratios))
    post = _soft_copy_posterior(mean_r, std_r)
    m_hat = int(round(mean_r)) if math.isfinite(mean_r) else None
    committed = post["top"] == 2 and post["mass"] >= COMMIT_MASS

    # lazy occurrence-lift placement (robust across repeat length 120..300)
    copy_starts = [c1, c2]
    cycle_offset = {X[i : i + KMER]: i for i in range(rlen - KMER + 1)}
    flank2_start = c2 + rlen
    left_anchor_pos = {context[i : i + KMER]: i for i in range(c1 - KMER)}
    right_anchor_pos = {
        context[flank2_start + i : flank2_start + i + KMER]: flank2_start + i
        for i in range(cl - flank2_start - KMER)
    }
    lift = LazyOccurrenceLift(
        cycle_offset=cycle_offset,
        copy_starts=copy_starts,
        repeat_length=rlen,
        left_anchor_pos=left_anchor_pos,
        right_anchor_pos=right_anchor_pos,
    )
    off = rlen - 110
    back = lift.place(X[off : off + KMER], context[flank2_start : flank2_start + KMER], +110)
    forward = lift.place(X[10 : 10 + KMER], context[0:KMER], -110)
    lone = lift.place(X[50:70])

    # graph-size check (linear): build one graph at full depth
    g = _simulate(context, np.random.default_rng(42))
    graph_size = g.node_count() + g.short_edge_count() + g.long_edge_count()

    checks = {
        "G1_graph_built": g.node_count() > 0 and g.short_edge_count() > 0,
        "G2_copy_number_rounds_to_2": m_hat == 2,
        "G3_commits_at_mass_0_95": committed,
        "G4_placement_both_copies": (
            back.resolved and back.occurrence == 1
            and forward.resolved and forward.occurrence == 0
        ),
        "G5_lone_read_abstains": (not lone.resolved and lone.occurrence is None),
        "G6_linear_size": graph_size <= 4 * len(context),
    }
    return {
        "accession": accession,
        "repeat_length": rlen,
        "spacer_length": len(spacer),
        "exact_repeat": exact,
        "flow_ratio": round(mean_r, 4),
        "flow_ratio_std": round(std_r, 4),
        "rounded_copy_number": m_hat,
        "top_posterior_mass": round(post["mass"], 6),
        "backward_occurrence": back.occurrence,
        "forward_occurrence": forward.occurrence,
        "graph_size": graph_size,
        "context_length": cl,
        "checks": checks,
        "passed": all(checks.values()),
    }


def run() -> dict:
    contract = json.loads(SOURCE_CONTRACT.read_text())
    panel = contract["panel"]
    rows = [_run_genome(entry) for entry in panel]
    payload = {
        "experiment": "v23_weighted_sphere_blind",
        "qualification_claimed": False,
        "inference_class": contract.get("inference_class"),
        "seed": contract.get("seed"),
        "source_contract_sha256": contract.get("selection_audit_sha256"),
        "panel_size": len(rows),
        "rows": rows,
        "passed": all(row["passed"] for row in rows),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
