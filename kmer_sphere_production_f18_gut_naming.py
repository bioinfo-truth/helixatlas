"""Production F18 — gut naming library (revealed dev).

F17's composition recovered 8 GC-spread clusters, but naming was biased to E. coli
because the panel's only bacteria were 3 E. coli.  F18 adds 9 gut reference genomes
(Bacteroides, Faecalibacterium, Bifidobacterium, Akkermansia, Roseburia,
Ruminococcus, Blautia, ...) and re-runs the cluster naming.

Prereg: docs/production-f18-gate-spec.md (frozen before this run).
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

RESULT = Path("results/kmer_sphere_production_f18_gut_naming.json")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")
GUT_DIR = Path("data/ncbi/production_f18_gut")
UNITIG_CACHE = Path("data/ncbi/production_f18_gut/unitigs_cache.json")

K = 25
SAMPLE_READS = 300_000
MIN_SUPPORT = 2
MIN_UNITIG = 500
K_CLUSTERS = 8
SEED = 7

# (accession, species label) — 3 E. coli + Segatella + 9 gut references
PANEL = [
    ("GCF_000005845.2", "Escherichia_coli_K12",
     "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz"),
    ("GCF_000801165.1", "Escherichia_coli_RM9387",
     "data/ncbi/production_e4_strains/GCF_000801165.1_genomic.fna.gz"),
    ("GCF_000732965.1", "Escherichia_coli_O157",
     "data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz"),
    ("GCF_002224675.1", "Segatella_copri",
     "data/ncbi/production_e4_strains/GCF_002224675.1_genomic.fna.gz"),
    ("GCF_014131755.1", "Bacteroides_thetaiotaomicron", str(GUT_DIR / "GCF_014131755.1_genomic.fna.gz")),
    ("GCF_000012825.1", "Phocaeicola_vulgatus", str(GUT_DIR / "GCF_000012825.1_genomic.fna.gz")),
    ("GCF_000025985.1", "Bacteroides_fragilis", str(GUT_DIR / "GCF_000025985.1_genomic.fna.gz")),
    ("GCF_000154385.1", "Faecalibacterium_prausnitzii", str(GUT_DIR / "GCF_000154385.1_genomic.fna.gz")),
    ("GCF_000196555.1", "Bifidobacterium_longum", str(GUT_DIR / "GCF_000196555.1_genomic.fna.gz")),
    ("GCF_009731575.1", "Akkermansia_muciniphila", str(GUT_DIR / "GCF_009731575.1_genomic.fna.gz")),
    ("GCF_900537995.1", "Roseburia_intestinalis", str(GUT_DIR / "GCF_900537995.1_genomic.fna.gz")),
    ("GCF_928721825.1", "Ruminococcus_bromii", str(GUT_DIR / "GCF_928721825.1_genomic.fna.gz")),
    ("GCF_025147765.1", "Blautia_obeum", str(GUT_DIR / "GCF_025147765.1_genomic.fna.gz")),
]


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
    # 1. panel (13 genomes)
    naming = ReferenceSphere()
    for acc, label, path in PANEL:
        naming.add_genome(_load(Path(path)), label, stride=7)

    # 2. unitigs (cached if available)
    if UNITIG_CACHE.exists():
        contigs = json.loads(UNITIG_CACHE.read_text())
    else:
        reads = _reservoir(META_R1, SAMPLE_READS)
        contigs = dedup_unitigs(
            int_unitigs(reads, k=K, min_support=MIN_SUPPORT, min_len=MIN_UNITIG)
        )
        UNITIG_CACHE.write_text(json.dumps(contigs))

    # 3. cluster (same as F17)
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
            for g, c2 in support.most_common(3)
        ] if matched else []
        bins.append({
            "cluster": c,
            "n_unitigs": len(members),
            "mean_gc": round(float(np.mean(gc)), 4) if gc else None,
            "top_matches": top,
        })

    payload = {
        "experiment": "production_f18_gut_naming",
        "qualification_claimed": False,
        "panel_genomes": len(PANEL),
        "n_unitigs_ge_500": len(contigs),
        "n_clusters": km.n_clusters,
        "bins": bins,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
