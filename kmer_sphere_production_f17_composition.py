"""Production F17 — real-metagenome contig-level composition (revealed dev).

F14 could not start (30k reads -> no >=500bp unitigs).  F15/F16 fixed it: int-keyed
unitigs + k=25 sweet spot produce hundreds of >=500bp unitigs at 300k reads.  F17
runs the composition half end-to-end: int_unitigs -> dedup -> TNF binning ->
k-means species clusters -> light multi-owner naming -> abundance.

Prereg: docs/production-f17-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans

from helixatlas_path.composition import tetranucleotide_frequency
from helixatlas_path.int_debruijn import dedup_unitigs, int_unitigs
from helixatlas_path.reference_sphere import ReferenceSphere

RESULT = Path("results/kmer_sphere_production_f17_composition.json")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")

K = 25
SAMPLE_READS = 300_000
MIN_SUPPORT = 2
MIN_UNITIG = 500
K_CLUSTERS = 8
SEED = 7

NAMING_REFS = [
    ("GCF_000005845.2",
     "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz"),
    ("GCF_000801165.1", "data/ncbi/production_e4_strains/GCF_000801165.1_genomic.fna.gz"),
    ("GCF_000732965.1", "data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz"),
    ("GCF_002224675.1", "data/ncbi/production_e4_strains/GCF_002224675.1_genomic.fna.gz"),
]
E_COLI = {"GCF_000005845.2", "GCF_000801165.1", "GCF_000732965.1"}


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


def _gc(seq: str) -> float:
    n = sum(1 for b in seq if b in "GC")
    d = sum(1 for b in seq if b in "ACGT")
    return n / d if d else 0.0


def _reservoir(path: Path, k: int) -> list[str]:
    rng = np.random.default_rng(SEED)
    res: list[str] = []
    i = 0
    with gzip.open(path, "rt") as f:
        it = iter(f)
        try:
            for _h in it:
                seq = next(it).strip()
                next(it)
                next(it)
                if i < k:
                    res.append(seq)
                else:
                    j = int(rng.integers(0, i + 1))
                    if j < k:
                        res[j] = seq
                i += 1
        except (EOFError, StopIteration):
            pass
    return res


def run() -> dict:
    naming = ReferenceSphere()
    for acc, path in NAMING_REFS:
        naming.add_genome(_load(Path(path)), acc, stride=7)

    reads = _reservoir(META_R1, SAMPLE_READS)
    contigs = [
        c for c in dedup_unitigs(int_unitigs(reads, k=K, min_support=MIN_SUPPORT, min_len=MIN_UNITIG))
    ]

    if len(contigs) < 2:
        payload = {
            "experiment": "production_f17_composition",
            "qualification_claimed": False,
            "reads_sampled": len(reads),
            "n_unitigs_ge_500": len(contigs),
            "status": "too_few_unitigs",
            "bins": [],
        }
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
        return payload

    vecs = np.asarray([tetranucleotide_frequency(u) for u in contigs])
    km = KMeans(n_clusters=min(K_CLUSTERS, len(contigs)), n_init=10, random_state=SEED).fit(vecs)
    labels = km.labels_

    bins = []
    for c in range(km.n_clusters):
        members = [contigs[i] for i in range(len(contigs)) if labels[i] == c]
        gc = [_gc(u) for u in members]
        support: Counter = Counter()
        matched = 0
        for u in members[:100]:
            for enc in naming.matched_encodings(u):
                matched += 1
                for g in naming.owners(enc):
                    support[g] += 1
        top = [
            {"genome": naming.names[g], "support": round(c2 / matched, 4)}
            for g, c2 in support.most_common(2)
        ] if matched else []
        bins.append({
            "cluster": c,
            "n_unitigs": len(members),
            "mean_gc": round(float(np.mean(gc)), 4) if gc else None,
            "top_matches": top,
            "is_ecoli": bool(top) and top[0]["genome"] in E_COLI,
        })

    payload = {
        "experiment": "production_f17_composition",
        "qualification_claimed": False,
        "reads_sampled": len(reads),
        "n_unitigs_ge_500": len(contigs),
        "n_clusters": km.n_clusters,
        "nontrivial_clusters": sum(1 for b in bins if b["n_unitigs"] >= 2),
        "cluster_gc_spread": {
            "min": min(b["mean_gc"] for b in bins if b["mean_gc"] is not None),
            "max": max(b["mean_gc"] for b in bins if b["mean_gc"] is not None),
        },
        "bins": bins,
        "ecoli_cluster_count": sum(1 for b in bins if b["is_ecoli"]),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
