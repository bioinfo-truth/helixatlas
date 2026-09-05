"""V23 weighted sphere — natural-repeat validation (§8.4).

Builds the weighted sphere from simulated reads over a REAL exact repeat taken
from a real genome (``GCF_000022565.1``, an already-opened V21z2 natural-repeat
source), with the layout

    flank1(100) + X(123) + spacer(371) + X(123) + flank2(160)

The repeat X occurs exactly twice; the spacer and flanks are unique.  The run
demonstrates, on natural material:

1. **accumulation -> collapse**: the occurrence-flow ratio of X k-mers to the
   unique interior spacer k-mers converges to the true copy number (2), and the
   soft posterior mass crosses the 0.95 commit threshold;
2. **lazy occurrence-lift**: a read in X is placed into copy 1 vs copy 2 by
   propagating a unique flank anchor's coordinate through the paired-link
   insert offset (both directions), and a lone repeat read abstains.

``qualification_claimed`` is ``False`` — revealed development on already-opened
material, not a fresh blind qualification.
"""

from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

import numpy as np

from helixatlas_path.lazy_lift import LazyOccurrenceLift
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_v23_weighted_natural.json")
SOURCE_CONTRACT = Path("results/kmer_sphere_v21z2_natural_repeat_source_contract.json")
GENOME_ROOT = Path("data/ncbi/v21z2_natural_repeat/refseq/bacteria")
ACCESSION = "GCF_000022565.1"

KMER = 20
READ_LENGTH = 100
INSERT = 210  # R2 starts +110 after R1
DEPTHS = (1, 2, 4, 8, 16, 32)
SEEDS_PER_DEPTH = 5
COMMIT_MASS = 0.95


def _load_contigs(accession: str) -> list[str]:
    acc_dir = GENOME_ROOT / accession
    fasta = next(acc_dir.glob("*.fna.gz"))
    seqs: list[str] = []
    name = None
    buf: list[str] = []
    with gzip.open(fasta, "rt") as f:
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


def _load_locus(accession: str) -> dict:
    data = json.loads(SOURCE_CONTRACT.read_text())
    for entry in data["panel"]:
        if entry.get("accession") == accession:
            return entry["locus"]
    raise KeyError(accession)


def _simulate(context: str, rng, depth: int) -> WeightedSphere:
    g = WeightedSphere(k=KMER)
    for _ in range(max(1, depth * len(context) // READ_LENGTH)):
        s = int(rng.integers(0, len(context) - READ_LENGTH + 1))
        read = context[s : s + READ_LENGTH]
        g.add_walk([read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)])
    for _ in range(max(0, depth * len(context) // INSERT)):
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


def run() -> dict:
    contigs = _load_contigs(ACCESSION)
    locus = _load_locus(ACCESSION)
    contig = contigs[locus["contig_index"]]
    cs = locus["context_start"]
    cl = locus["context_length"]
    context = contig[cs : cs + cl]
    rlen = locus["repeat_length"]
    c1 = locus["copy1_start"] - cs  # copy 1 start, relative to context
    c2 = locus["copy2_start"] - cs  # copy 2 start
    X = context[c1 : c1 + rlen]
    assert context[c2 : c2 + rlen] == X, "not an exact repeat"

    spacer = context[c1 + rlen : c2]
    local_mult = {context[i : i + KMER]: 0 for i in range(len(context) - KMER + 1)}
    for i in range(len(context) - KMER + 1):
        local_mult[context[i : i + KMER]] += 1
    # reference = unique (1x) interior spacer k-mers; repeat = exactly-2x X k-mers
    reference = {
        spacer[i : i + KMER]
        for i in range(20, len(spacer) - KMER + 1 - 20)
        if local_mult[spacer[i : i + KMER]] == 1
    }
    repeat = {X[i : i + KMER] for i in range(rlen - KMER + 1) if local_mult[X[i : i + KMER]] == 2}
    assert len(reference) > 50, "not enough unique reference k-mers"
    assert len(repeat) > 20, "not enough exactly-2x repeat k-mers"
    # the spacer carries a partial overlap of X, so some X k-mers occur 3x
    x_kmer_mult = {m: sum(1 for i in range(rlen - KMER + 1) if local_mult[X[i : i + KMER]] == m) for m in (2, 3)}
    spacer_overlaps_repeat = x_kmer_mult.get(3, 0) > 0

    accumulation = {}
    for depth in DEPTHS:
        ratios = []
        for seed in range(SEEDS_PER_DEPTH):
            g = _simulate(context, np.random.default_rng(2000 + seed), depth)
            ratios.append(_flow_ratio(g, repeat, reference))
        mean_r = float(np.mean(ratios))
        std_r = float(np.std(ratios))
        post = _soft_copy_posterior(mean_r, std_r)
        m_hat = int(round(mean_r)) if math.isfinite(mean_r) else None
        committed = post["top"] == 2 and post["mass"] >= COMMIT_MASS
        accumulation[depth] = {
            "mean_flow_ratio": mean_r,
            "std_flow_ratio": std_r,
            "rounded_copy_number": m_hat,
            "top_posterior_copy": post["top"],
            "top_posterior_mass": post["mass"],
            "committed": committed,
        }

    # lazy occurrence-lift across the spaced natural repeat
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

    # backward: R1 in X2 (copy 1), R2 in flank2 -> +110 propagation
    x2_kmer = X[40:60]
    r2_pos = c2 + 40 + 110
    flank2_kmer = context[r2_pos : r2_pos + KMER]
    back = lift.place(x2_kmer, flank2_kmer, partner_offset=+110)
    # forward: R1 in flank1, R2 in X1 (copy 0) -> -110 propagation
    x1_kmer = X[10:30]
    flank1_kmer = context[0:KMER]
    forward = lift.place(x1_kmer, flank1_kmer, partner_offset=-110)
    # lone repeat read -> ambiguous
    lone = lift.place(X[50:70])

    full = accumulation[DEPTHS[-1]]
    checks = {
        "G1_natural_repeat_is_exact": context[c2 : c2 + rlen] == X,
        "G2_collapse_converges_to_true_copy_number": (
            full["rounded_copy_number"] == 2
            and full["top_posterior_copy"] == 2
            and full["top_posterior_mass"] >= COMMIT_MASS
        ),
        "G3_backward_anchor_places_copy2": (
            back.resolved and back.kind == "repeat" and back.occurrence == 1
        ),
        "G4_forward_anchor_places_copy1": (
            forward.resolved and forward.kind == "repeat" and forward.occurrence == 0
        ),
        "G5_lone_repeat_read_abstains": (
            not lone.resolved and lone.kind == "repeat" and lone.occurrence is None
        ),
        "G6_full_depth_commits": full["committed"],
    }
    from dataclasses import asdict

    payload = {
        "experiment": "v23_weighted_sphere_natural",
        "qualification_claimed": False,
        "accession": ACCESSION,
        "contig": locus.get("contig_index"),
        "context_start": cs,
        "context_length": cl,
        "repeat_length": rlen,
        "spacer_length": len(spacer),
        "copy_starts_relative": copy_starts,
        "true_copy_number": 2,
        "x_kmer_multiplicity_distribution": x_kmer_mult,
        "spacer_overlaps_repeat": spacer_overlaps_repeat,
        "accumulation": accumulation,
        "backward_placement": asdict(back),
        "forward_placement": asdict(forward),
        "lone_placement": asdict(lone),
        "checks": checks,
        "passed": all(checks.values()),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
