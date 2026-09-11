"""Production F11 — reference-free major-context bootstrap (revealed dev).

F10's coordinate lift needs a coordinate anchor (major_context), which it took
from the truth (K-12).  F11 bootstraps that anchor reference-free: run greedy
major_paths (F9, repeat-mis-assembled), use its output as major_context, then
re-run the coordinate lift and measure whether it self-corrects the repeat
mis-assembly (k12_follow).

Prereg: docs/production-f11-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np

from helixatlas_path import (
    PairObservation,
    SphereEvidenceConfig,
    build_pair_independent_e0,
    build_resolution_equivalence,
)
from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.read_errors import apply_read_errors
from helixatlas_path.resolution_equivalence import coordinate_consensus
from helixatlas_path.weighted_sphere import WeightedSphere, major_paths

RESULT = Path("results/kmer_sphere_production_f11_bootstrap.json")

KMER = 20
WINDOW = 10_000
READ_LEN = 100
INSERT = 210
SEED = 7

REFERENCES = [
    ("K-12", "GCF_000005845.2",
     "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz"),
    ("RM9387", "GCF_000801165.1",
     "data/ncbi/production_e4_strains/GCF_000801165.1_genomic.fna.gz"),
    ("O157:H7", "GCF_000732965.1",
     "data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz"),
]
READ_COUNTS = [12000, 4000, 4000]  # K-12 dominant r=3


def _load(path: Path) -> str:
    seqs: list[str] = []
    name = None
    buf: list[str] = []
    with gzip.open(path, "rt") as f:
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
    return "".join(seqs)


def _kmer_walk(seq: str, k: int = KMER) -> list[str]:
    return [seq[i : i + k] for i in range(len(seq) - k + 1) if set(seq[i : i + k]) <= set("ACGT")]


def _k12_follow(seq: str, k12: str) -> float:
    k12set = set(_kmer_walk(k12))
    ks = _kmer_walk(seq)
    return sum(1 for k in ks if k in k12set) / len(ks) if ks else float("nan")


def _greedy_context(pairs: list[PairObservation]) -> tuple[str, list[str]]:
    sphere = WeightedSphere(k=KMER)
    for p in pairs:
        sphere.add_walk(_kmer_walk(p.r1))
        sphere.add_walk(_kmer_walk(reverse_complement(p.r2)))
    contigs = major_paths(sphere, min_support=2, min_len=500)
    contigs = sorted(contigs, key=len, reverse=True)
    return "".join(contigs), contigs


def run() -> dict:
    refs = [_load(Path(p))[:WINDOW] for _, _, p in REFERENCES]
    k12 = refs[0]

    rng = np.random.default_rng(SEED)
    pairs: list[PairObservation] = []
    for wi, (w, n) in enumerate(zip(refs, READ_COUNTS)):
        for _ in range(n):
            s = int(rng.integers(0, len(w) - INSERT + 1))
            r1 = w[s : s + READ_LEN]
            r2f = w[s + INSERT - READ_LEN : s + INSERT]
            r1 = apply_read_errors(r1, rng)
            r2f = apply_read_errors(r2f, rng)
            pairs.append(PairObservation(f"{wi}:{s}", r1, reverse_complement(r2f)))

    bootstrap, greedy_contigs = _greedy_context(pairs)

    config = SphereEvidenceConfig(
        kmer=KMER, path_start=0, path_end=len(bootstrap),
        minimum_edge_read_support=2, minimum_segment_nodes=8,
    )
    evidence = build_pair_independent_e0(pairs, bootstrap, config)
    equivalence, audit = build_resolution_equivalence(evidence, bootstrap, config)
    consensus = coordinate_consensus(equivalence)

    payload = {
        "experiment": "production_f11_bootstrap",
        "qualification_claimed": False,
        "window": WINDOW,
        "bootstrap": {
            "n_greedy_contigs": len(greedy_contigs),
            "longest_contig": len(greedy_contigs[0]) if greedy_contigs else 0,
            "bootstrap_length": len(bootstrap),
            "bootstrap_k12_follow": round(_k12_follow(bootstrap, k12), 4),
        },
        "resolution_audit": {
            "status": audit["status"],
            "lifted_walk_count": audit["lifted_walk_count"],
        },
        "bootstrapped_consensus": {
            "length": len(consensus),
            "gap_bases": consensus.count("N"),
            "k12_follow": round(_k12_follow(consensus, k12), 4),
        },
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
