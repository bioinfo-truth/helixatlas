"""Production F7 — real-metagenome end-to-end pipeline (revealed dev).

Consolidates the validated reference-free primitives into one species-profiling
pipeline on the real ERR16080110 metagenome:

  composition (TNF) binning  ->  per-bin multi-owner naming  ->  abundance profile

F3's read-level last-wins split one E. coli population into three strain labels
(K-12 35.7% / RM9387 24.6% / O157 18.6%).  F7 bins first, then names: because
composition cannot split near-identical strains (F6: 28-46% ~ chance), the three
E. coli strains collapse into ONE bin, named "E. coli overlap cluster" by the
multi-owner ReferenceSphere (F5) instead of three arbitrary labels.

Prereg: docs/production-f7-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans

from helixatlas_path.composition import tetranucleotide_frequency
from helixatlas_path.reference_sphere import ReferenceSphere

RESULT = Path("results/kmer_sphere_production_f7_pipeline.json")
DATA_ROOT = Path("data/ncbi")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")

SAMPLE_READS = 200_000
K_CLUSTERS = 10
KMER = 20
PANEL_STRIDE = 200
N_NAME_READS = 500  # reads sampled per bin for naming
SEED = 7

E_COLI_ACCESSIONS = {"GCF_000005845.2", "GCF_000801165.1", "GCF_000732965.1"}

CONTROLLED_REFS = [
    ("GCF_000005845.2",
     "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz"),
    ("GCF_000801165.1", "data/ncbi/production_e4_strains/GCF_000801165.1_genomic.fna.gz"),
    ("GCF_000732965.1", "data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz"),
    ("GCF_002224675.1", "data/ncbi/production_e4_strains/GCF_002224675.1_genomic.fna.gz"),
]


def _accession(name: str) -> str:
    m = re.match(r"(GC[AF]_\d+\.\d+)", name)
    return m.group(1) if m else name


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


def _panel() -> tuple[ReferenceSphere, list[str]]:
    paths = sorted(
        p
        for p in DATA_ROOT.glob("**/*.fna.gz")
        if "production_f3_metagenome" not in str(p)
        and "production_f2_mock" not in str(p)
    )
    seen: set[str] = set()
    chosen: list[Path] = []
    for p in paths:
        acc = _accession(p.name)
        if acc not in seen:
            seen.add(acc)
            chosen.append(p)
        if len(chosen) >= 200:
            break
    sphere = ReferenceSphere()
    names: list[str] = []
    for p in chosen:
        acc = _accession(p.name)
        sphere.add_genome(_load(p), acc, PANEL_STRIDE)
        names.append(acc)
    return sphere, names


def _reservoir(path: Path, k: int) -> list[str]:
    rng = np.random.default_rng(7)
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


def _gc(seq: str) -> float:
    n = sum(1 for b in seq if b in "GC")
    d = sum(1 for b in seq if b in "ACGT")
    return n / d if d else 0.0


def _name_bin(reads: list[str], sphere: ReferenceSphere) -> dict:
    support: Counter = Counter()
    matched = 0
    rng = np.random.default_rng(SEED)
    sample = list(reads) if len(reads) <= N_NAME_READS else list(rng.choice(reads, N_NAME_READS, replace=False))
    for read in sample:
        for enc in sphere.matched_encodings(read):
            matched += 1
            for g in sphere.owners(enc):
                support[g] += 1
    top = [
        {"genome": sphere.names[g], "support": round(c / matched, 4)}
        for g, c in support.most_common(5)
    ] if matched else []
    ecoli_top = [t for t in top if t["genome"] in E_COLI_ACCESSIONS]
    return {
        "matched_kmer_instances": matched,
        "top_matches": top,
        "top_is_ecoli": bool(ecoli_top) and ecoli_top[0] == top[0],
        "ecoli_strains_in_top": [t["genome"] for t in ecoli_top],
    }


def _controlled_arm() -> dict:
    """Controlled: 3 E. coli + Segatella reads -> bin-then-name (K=2 species bins)."""
    sphere = ReferenceSphere()
    for acc, path in CONTROLLED_REFS:
        sphere.add_genome(_load(Path(path)), acc, 25)
    # simulate 3000 reads/genome, forward strand
    rng = np.random.default_rng(SEED)
    reads: list[str] = []
    true_species: list[str] = []
    for acc, path in CONTROLLED_REFS:
        g = _load(Path(path))
        for _ in range(3000):
            s = int(rng.integers(0, len(g) - 100 + 1))
            read = g[s : s + 100]
            if "N" in read:
                continue
            reads.append(read)
            true_species.append("ecoli" if acc in E_COLI_ACCESSIONS else "segatella")
    vecs = [tetranucleotide_frequency(r) for r in reads]
    X = np.asarray(vecs)
    km = KMeans(n_clusters=2, n_init=10, random_state=7).fit(X)
    labels = km.labels_

    bins = []
    for c in range(2):
        members = [reads[i] for i in range(len(reads)) if labels[i] == c]
        members_species = [true_species[i] for i in range(len(reads)) if labels[i] == c]
        support = Counter()
        matched = 0
        rng2 = np.random.default_rng(SEED)
        sample = list(members) if len(members) <= N_NAME_READS else list(rng2.choice(members, N_NAME_READS, replace=False))
        for r in sample:
            for enc in sphere.matched_encodings(r):
                matched += 1
                for g in sphere.owners(enc):
                    support[g] += 1
        top = [
            {"genome": sphere.names[g], "support": round(c2 / matched, 4)}
            for g, c2 in support.most_common(4)
        ] if matched else []
        ecoli_top = [t for t in top if t["genome"] in E_COLI_ACCESSIONS]
        species_counts = Counter(members_species)
        bins.append(
            {
                "cluster": c,
                "size": len(members),
                "species_mix": dict(species_counts),
                "top_matches": top,
                "is_ecoli_bin": bool(ecoli_top) and ecoli_top[0] == top[0],
            }
        )
    return {
        "n_reads": len(reads),
        "bins": bins,
        "ecoli_bin_count": sum(1 for b in bins if b["is_ecoli_bin"]),
    }


def run() -> dict:
    sphere, _names = _panel()
    reads = _reservoir(META_R1, SAMPLE_READS)

    vecs: list[np.ndarray] = []
    gcs: list[float] = []
    kept: list[str] = []
    for r in reads:
        if len(r) < 80:
            continue
        v = tetranucleotide_frequency(r)
        if v.sum() <= 0:
            continue
        vecs.append(v)
        gcs.append(_gc(r))
        kept.append(r)
    X = np.asarray(vecs)
    gcs = np.asarray(gcs)
    km = KMeans(n_clusters=K_CLUSTERS, n_init=10, random_state=7).fit(X)
    labels = km.labels_

    # per-bin read lists
    bin_reads: dict[int, list[str]] = {c: [] for c in range(K_CLUSTERS)}
    for r, c in zip(kept, labels):
        bin_reads[int(c)].append(r)

    bins = []
    nontrivial = 0
    for c in range(K_CLUSTERS):
        members = bin_reads[c]
        size = len(members)
        frac = size / len(kept)
        name = _name_bin(members, sphere) if members else {"top_matches": [], "top_is_ecoli": False, "ecoli_strains_in_top": [], "matched_kmer_instances": 0}
        if frac >= 0.02:
            nontrivial += 1
        bins.append(
            {
                "cluster": c,
                "size": size,
                "fraction": round(frac, 4),
                "mean_gc": round(float(gcs[labels == c].mean()), 4) if size else None,
                "naming": name,
            }
        )

    # G3: bins whose TOP match is an E. coli strain (should be 1, not 3)
    ecoli_bins = [b for b in bins if b["naming"]["top_is_ecoli"]]

    # G2: intra-bin spread vs inter-bin centroid distance
    centroids = km.cluster_centers_
    intra = []
    for c in range(K_CLUSTERS):
        m = labels == c
        if m.sum() > 1:
            intra.append(float(np.linalg.norm(X[m] - centroids[c], axis=1).mean()))
    inter = []
    for i in range(K_CLUSTERS):
        for j in range(i + 1, K_CLUSTERS):
            inter.append(float(np.linalg.norm(centroids[i] - centroids[j])))
    mean_intra = float(np.mean(intra)) if intra else 0.0
    mean_inter = float(np.mean(inter)) if inter else 0.0

    payload = {
        "experiment": "production_f7_pipeline",
        "qualification_claimed": False,
        "reads_sampled": SAMPLE_READS,
        "reads_clustered": len(kept),
        "n_clusters": K_CLUSTERS,
        "nontrivial_bins": nontrivial,
        "mean_intra_bin_distance": round(mean_intra, 6),
        "mean_inter_bin_distance": round(mean_inter, 6),
        "bins": bins,
        "ecoli_bin_count": len(ecoli_bins),
        "ecoli_bins": [
            {
                "cluster": b["cluster"],
                "fraction": b["fraction"],
                "top_matches": b["naming"]["top_matches"][:3],
                "ecoli_strains_in_top": b["naming"]["ecoli_strains_in_top"],
            }
            for b in ecoli_bins
        ],
        "controlled_arm": _controlled_arm(),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
