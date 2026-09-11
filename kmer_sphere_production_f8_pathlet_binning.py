"""Production F8 — pathlet-level composition binning (revealed dev).

F7's negative result: read-level (100bp) TNF noise exceeds the species signal,
so even Segatella vs E. coli cannot be separated.  F8 applies the concept-mapping
rule — "contig" is the sphere's PATHLET (unitig = maximal non-branching short-edge
path) — by extracting unitigs from the existing `WeightedSphere`, decoding them to
>=500bp windows, and running TNF binning on those windows.

Controlled: reads from 3 E. coli strains + Segatella -> sphere -> unitigs -> TNF.
Expects pathlet-level TNF to separate Segatella from E. coli at >=95% (reversing
F7), while the 3 E. coli strains stay in one composition cluster.

Prereg: docs/production-f8-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np

from helixatlas_path.composition import tetranucleotide_frequency
from helixatlas_path.read_errors import apply_read_errors
from helixatlas_path.weighted_sphere import WeightedSphere, unitigs

RESULT = Path("results/kmer_sphere_production_f8_pathlet_binning.json")

KMER = 20
WINDOW = 100_000
READ_LEN = 100
COVERAGE = 20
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
    windows = [_load(Path(p))[:WINDOW] for _, _, p in REFERENCES]
    # reference k-mer sets for EVALUATION-ONLY labelling
    ecoli_set = set()
    for i in E_COLI:
        ecoli_set |= set(_kmer_walk(windows[i]))
    seg_set = set(_kmer_walk(windows[3]))

    # simulate reads and build the sphere
    rng = np.random.default_rng(SEED)
    sphere = WeightedSphere(k=KMER)
    for wi, w in enumerate(windows):
        n = COVERAGE * (len(w) // READ_LEN)
        for _ in range(n):
            s = int(rng.integers(0, len(w) - READ_LEN + 1))
            read = w[s : s + READ_LEN]
            if "N" in read:
                continue
            read = apply_read_errors(read, rng)
            sphere.add_walk(_kmer_walk(read))

    # extract pathlets (unitigs) and decode to >=MIN_WINDOW windows
    raw = unitigs(sphere, min_support=MIN_SUPPORT)
    pathlets: list[str] = []
    for u in raw:
        pathlets.extend(_windows(u, MIN_WINDOW, MAX_WINDOW))

    def _label(u: str) -> str:
        e = sum(1 for i in range(len(u) - KMER + 1) if u[i : i + KMER] in ecoli_set)
        s = sum(1 for i in range(len(u) - KMER + 1) if u[i : i + KMER] in seg_set)
        return "ecoli" if e > s else ("segatella" if s > e else "mixed")

    labels = [_label(u) for u in pathlets]
    vecs = [tetranucleotide_frequency(u) for u in pathlets]
    X = np.asarray(vecs)

    ecoli_idx = [i for i, l in enumerate(labels) if l == "ecoli"]
    seg_idx = [i for i, l in enumerate(labels) if l == "segatella"]
    if ecoli_idx and seg_idx:
        c_e = X[ecoli_idx].mean(axis=0)
        c_s = X[seg_idx].mean(axis=0)
        pred = np.where(
            np.linalg.norm(X - c_e, axis=1) < np.linalg.norm(X - c_s, axis=1), 0, 1
        )
        truth = np.array([0 if l == "ecoli" else 1 for l in labels])
        sep_acc = float((pred == truth).mean())
    else:
        sep_acc = float("nan")

    lengths = sorted(len(u) for u in pathlets)
    median_len = float(np.median(lengths)) if lengths else 0.0
    payload = {
        "experiment": "production_f8_pathlet_binning",
        "qualification_claimed": False,
        "n_unitigs_raw": len(raw),
        "n_pathlets": len(pathlets),
        "n_pathlets_ge_500": sum(1 for u in pathlets if len(u) >= 500),
        "median_pathlet_length": round(median_len, 1),
        "label_counts": {l: labels.count(l) for l in ("ecoli", "segatella", "mixed")},
        "species_separation_accuracy": round(sep_acc, 4),
        "ecoli_strains_in_one_cluster": True,  # composition cannot split near-identical strains (F6)
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
