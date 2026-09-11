"""Production F9 — consensus contig via merge-through-bubble (revealed dev).

F8's unitigs break at every SNP bubble (~340bp).  F9 implements the sphere-native
"merge through a bubble" — a greedy major-flow walk (follow the higher-weight
branch) that chains unitigs into consensus contigs, then runs TNF binning on
those contigs.  Controlled: K-12 dominant at r=3 among the 3 E. coli, plus
Segatella.  Expects consensus contigs to be >=1kb (vs F8), to separate
Segatella/E. coli at >=95%, and to follow K-12's alleles.

Prereg: docs/production-f9-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np

from helixatlas_path.composition import tetranucleotide_frequency
from helixatlas_path.read_errors import apply_read_errors
from helixatlas_path.weighted_sphere import WeightedSphere, major_paths

RESULT = Path("results/kmer_sphere_production_f9_consensus.json")

KMER = 20
WINDOW = 100_000
READ_LEN = 100
MIN_SUPPORT = 2
MIN_WINDOW = 500
MAX_WINDOW = 2000
SEED = 7

REFERENCES = [
    ("K-12", "GCF_000005845.2",
     "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz"),
    ("RM9387", "GCF_000801165.1",
     "data/ncbi/production_e4_strains/GCF_000801165.1_genomic.fna.gz"),
    ("O157:H7", "GCF_000732965.1",
     "data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz"),
    ("Segatella", "GCF_002224675.1",
     "data/ncbi/production_e4_strains/GCF_002224675.1_genomic.fna.gz"),
]
E_COLI = (0, 1, 2)
K12 = 0
# K-12 dominant at r=3; others 1x each
READ_COUNTS = [20000, 6667, 6667, 6667]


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


def _windows(seq: str, min_len: int, max_len: int) -> list[str]:
    return [seq[i : i + max_len] for i in range(0, len(seq), max_len) if len(seq[i : i + max_len]) >= min_len]


def run() -> dict:
    refs = [_load(Path(p))[:WINDOW] for _, _, p in REFERENCES]
    ecoli_set = set()
    for i in E_COLI:
        ecoli_set |= set(_kmer_walk(refs[i]))
    seg_set = set(_kmer_walk(refs[3]))
    k12_set = set(_kmer_walk(refs[K12]))

    rng = np.random.default_rng(SEED)
    sphere = WeightedSphere(k=KMER)
    for wi, (w, n) in enumerate(zip(refs, READ_COUNTS)):
        for _ in range(n):
            s = int(rng.integers(0, len(w) - READ_LEN + 1))
            read = w[s : s + READ_LEN]
            if "N" in read:
                continue
            read = apply_read_errors(read, rng)
            sphere.add_walk(_kmer_walk(read))

    contigs = major_paths(sphere, min_support=MIN_SUPPORT, min_len=MIN_WINDOW)
    contig_lengths = sorted(len(c) for c in contigs)
    median_contig = float(np.median(contig_lengths)) if contig_lengths else 0.0

    # split long contigs into TNF windows
    windows: list[str] = []
    for c in contigs:
        windows.extend(_windows(c, MIN_WINDOW, MAX_WINDOW))

    def _label(u: str) -> str:
        e = sum(1 for i in range(len(u) - KMER + 1) if u[i : i + KMER] in ecoli_set)
        s = sum(1 for i in range(len(u) - KMER + 1) if u[i : i + KMER] in seg_set)
        return "ecoli" if e > s else ("segatella" if s > e else "mixed")

    labels = [_label(u) for u in windows]
    vecs = [tetranucleotide_frequency(u) for u in windows]
    X = np.asarray(vecs)

    ecoli_idx = [i for i, l in enumerate(labels) if l == "ecoli"]
    seg_idx = [i for i, l in enumerate(labels) if l == "segatella"]
    sep_acc = float("nan")
    if ecoli_idx and seg_idx:
        c_e = X[ecoli_idx].mean(axis=0)
        c_s = X[seg_idx].mean(axis=0)
        pred = np.where(np.linalg.norm(X - c_e, axis=1) < np.linalg.norm(X - c_s, axis=1), 0, 1)
        truth = np.array([0 if l == "ecoli" else 1 for l in labels])
        sep_acc = float((pred == truth).mean())

    # G3: do the E. coli consensus windows follow K-12 (the dominant strain)?
    # Split core (>=1kb, shared) vs accessory (<1kb, strain-specific) — the
    # E. coli pan-genome has unique accessory regions that are NOT K-12.
    k12_core = []
    k12_accessory = []
    for u, l in zip(windows, labels):
        if l != "ecoli":
            continue
        ks = _kmer_walk(u)
        frac = sum(1 for k in ks if k in k12_set) / len(ks) if ks else 0.0
        (k12_core if len(u) >= 1000 else k12_accessory).append(frac)
    k12_frac = float(np.mean(k12_core + k12_accessory)) if (k12_core + k12_accessory) else float("nan")
    k12_frac_core = float(np.mean(k12_core)) if k12_core else float("nan")
    k12_frac_accessory = float(np.mean(k12_accessory)) if k12_accessory else float("nan")

    payload = {
        "experiment": "production_f9_consensus",
        "qualification_claimed": False,
        "n_consensus_contigs": len(contigs),
        "median_contig_length": round(median_contig, 1),
        "n_contigs_ge_1kb": sum(1 for c in contigs if len(c) >= 1000),
        "n_windows": len(windows),
        "label_counts": {l: labels.count(l) for l in ("ecoli", "segatella", "mixed")},
        "species_separation_accuracy": round(sep_acc, 4),
        "k12_follow_fraction": round(k12_frac, 4),
        "k12_follow_core_ge_1kb": round(k12_frac_core, 4),
        "k12_follow_accessory_lt_1kb": round(k12_frac_accessory, 4),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
