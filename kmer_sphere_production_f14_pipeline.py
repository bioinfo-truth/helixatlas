"""Production F14 — real-metagenome end-to-end reference-free pipeline.

Assembles the validated primitives into one reference-free pipeline on
ERR16080110: reads -> WeightedSphere (short edges) -> unitigs (F8) ->
tetranucleotide-frequency binning (F6) -> abundance, with light multi-owner
naming (F5, 4-genome panel).  Shows contig-level composition recovers species
structure where F7's read-level binning failed.

Prereg: docs/production-f14-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans

from helixatlas_path.composition import tetranucleotide_frequency
from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.reference_sphere import ReferenceSphere
from helixatlas_path.weighted_sphere import WeightedSphere, unitigs

RESULT = Path("results/kmer_sphere_production_f14_pipeline.json")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")

KMER = 20
SAMPLE_READS = 30_000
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


def _kmer_walk(seq: str, k: int = KMER) -> list[str]:
    return [seq[i : i + k] for i in range(len(seq) - k + 1) if set(seq[i : i + k]) <= set("ACGT")]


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


def _naming_sphere() -> ReferenceSphere:
    sphere = ReferenceSphere()
    for acc, path in NAMING_REFS:
        sphere.add_genome(_load(Path(path)), acc, stride=7)
    return sphere


def run() -> dict:
    naming = _naming_sphere()
    reads = _reservoir(META_R1, SAMPLE_READS)

    sphere = WeightedSphere(k=KMER)
    for r in reads:
        sphere.add_walk(_kmer_walk(r))
        sphere.add_walk(_kmer_walk(reverse_complement(r)))

    raw = unitigs(sphere, min_support=MIN_SUPPORT)
    raw_lens = sorted(len(u) for u in raw)
    contigs = [u for u in raw if len(u) >= MIN_UNITIG]

    if not contigs:
        payload = {
            "experiment": "production_f14_pipeline",
            "qualification_claimed": False,
            "reads_sampled": len(reads),
            "n_raw_unitigs": len(raw),
            "max_unitig_length": raw_lens[-1] if raw_lens else 0,
            "median_unitig_length": int(np.median(raw_lens)) if raw_lens else 0,
            "n_unitigs_ge_500": 0,
            "n_clusters": 0,
            "bins": [],
            "status": "no_contigs_ge_500bp_at_this_depth",
        }
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
        return payload

    vecs = [tetranucleotide_frequency(u) for u in contigs]
    X = np.asarray(vecs)
    km = KMeans(n_clusters=min(K_CLUSTERS, len(contigs)), n_init=10, random_state=SEED).fit(X)
    labels = km.labels_

    bins = []
    for c in range(km.n_clusters):
        members = [contigs[i] for i in range(len(contigs)) if labels[i] == c]
        gc = [float(_gc(u)) for u in members]
        # light naming: match sampled k-mers to the 4-genome panel
        support: Counter = Counter()
        matched = 0
        for u in members[:200]:
            for enc in naming.matched_encodings(u):
                matched += 1
                for g in naming.owners(enc):
                    support[g] += 1
        top = [
            {"genome": naming.names[g], "support": round(c2 / matched, 4)}
            for g, c2 in support.most_common(3)
        ] if matched else []
        bins.append({
            "cluster": c,
            "n_unitigs": len(members),
            "mean_gc": round(float(np.mean(gc)), 4) if gc else None,
            "top_matches": top,
            "is_ecoli": bool(top) and top[0]["genome"] in E_COLI,
        })

    payload = {
        "experiment": "production_f14_pipeline",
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
