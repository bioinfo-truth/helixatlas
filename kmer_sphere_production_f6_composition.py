"""Production F6 — reference-free composition binning (revealed dev).

Adds the composition half of MetaBAT2/CONCOCT-style binning: strand-symmetric
tetranucleotide frequency (TNF).  It is depth-independent, so it separates
SPECIES even in a shallow, diverse metagenome where F4's coverage-only binning
collapsed to singletons.  Two demonstrations:

1. Controlled (distance scale): synthetic 2kb contigs from 3 E. coli strains +
   a Segatella outgroup; between-species TNF distance should dominate
   within-species distance (G1), while the 3 near-identical E. coli strains do
   NOT separate (G2, composition's strain-level limit).
2. Real (structure): TNF-cluster 50k ERR16080110 reads and report non-trivial
   composition clusters where coverage was flat (G3).

Prereg: docs/production-f6-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans

from helixatlas_path.composition import tetranucleotide_frequency, tnf_distance

RESULT = Path("results/kmer_sphere_production_f6_composition.json")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")

CONTIG_LEN = 2000
N_CONTIGS = 2000
META_READS = 50_000
K_CLUSTERS = 8
KMER = 20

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


def _cut_contigs(genome: str, length: int, cap: int) -> list[str]:
    """Non-overlapping ``length``-bp windows, skipping any that contain 'N'."""
    out: list[str] = []
    for start in range(0, len(genome) - length + 1, length):
        win = genome[start : start + length]
        if "N" in win:
            continue
        out.append(win)
        if len(out) >= cap:
            break
    return out


def _gc(seq: str) -> float:
    n = sum(1 for b in seq if b in "GC")
    d = sum(1 for b in seq if b in "ACGT")
    return n / d if d else 0.0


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


def run() -> dict:
    # ---- controlled: contig TNF centroids + intra-spread -----------------
    names = [r[0] for r in REFERENCES]
    centroids: list[np.ndarray] = []
    intra_spread: list[float] = []
    all_x: list[np.ndarray] = []
    all_labels: list[int] = []
    for gi, (_name, _acc, path) in enumerate(REFERENCES):
        contigs = _cut_contigs(_load(Path(path)), CONTIG_LEN, N_CONTIGS)
        x = np.asarray([tetranucleotide_frequency(c) for c in contigs])
        centroid = x.mean(axis=0)
        centroids.append(centroid)
        intra_spread.append(float(np.linalg.norm(x - centroid, axis=1).mean()))
        all_x.append(x)
        all_labels.extend([gi] * len(x))
    C = np.asarray(centroids)
    X_all = np.vstack(all_x)
    # nearest-centroid classification (per-contig, 2kb granularity)
    dmat = np.linalg.norm(X_all[:, None, :] - C[None, :, :], axis=-1)
    pred = dmat.argmin(axis=1)
    labels_arr = np.asarray(all_labels)
    per_genome_accuracy = {
        names[gi]: round(float((pred[labels_arr == gi] == gi).mean()), 4) for gi in range(len(names))
    }
    overall_accuracy = float((pred == labels_arr).mean())

    def cd(i: int, j: int) -> float:
        return tnf_distance(centroids[i], centroids[j])

    d_between = float(np.mean([cd(3, j) for j in E_COLI]))
    d_within = float(np.mean([cd(i, j) for i in E_COLI for j in E_COLI if i < j]))
    mean_intra = float(np.mean([intra_spread[i] for i in E_COLI]))

    controlled = {
        "contigs_per_genome": N_CONTIGS,
        "contig_length": CONTIG_LEN,
        "between_species_distance": round(d_between, 6),
        "within_species_distance": round(d_within, 6),
        "mean_intra_strain_spread": round(mean_intra, 6),
        "ratio_between_over_within": round(d_between / d_within, 4) if d_within else None,
        "ratio_within_over_intra": round(d_within / mean_intra, 4) if mean_intra else None,
        "pairwise_centroid_distance": {
            f"{names[i]}|{names[j]}": round(cd(i, j), 6)
            for i in range(len(names))
            for j in range(i + 1, len(names))
        },
        "nearest_centroid_accuracy": {
            "overall": round(overall_accuracy, 4),
            "per_genome": per_genome_accuracy,
        },
    }

    # ---- real: TNF clustering of metagenome reads ------------------------
    reads = _reservoir(META_R1, META_READS)
    vecs = []
    gcs = []
    kept = 0
    for r in reads:
        if len(r) < 80:
            continue
        v = tetranucleotide_frequency(r)
        if v.sum() <= 0:
            continue
        vecs.append(v)
        gcs.append(_gc(r))
        kept += 1

    X = np.asarray(vecs)
    gcs = np.asarray(gcs)
    km = KMeans(n_clusters=K_CLUSTERS, n_init=10, random_state=7).fit(X)
    labels = km.labels_
    cluster_report = []
    for c in range(K_CLUSTERS):
        mask = labels == c
        size = int(mask.sum())
        cluster_report.append(
            {
                "cluster": c,
                "size": size,
                "fraction": round(size / kept, 4),
                "mean_gc": round(float(gcs[mask].mean()), 4) if size else None,
            }
        )
    nontrivial = [c for c in cluster_report if c["size"] >= 0.01 * kept]

    real = {
        "reads_sampled": len(reads),
        "reads_clustered": kept,
        "n_clusters": K_CLUSTERS,
        "nontrivial_clusters": len(nontrivial),
        "clusters": cluster_report,
    }

    payload = {
        "experiment": "production_f6_composition",
        "qualification_claimed": False,
        "controlled": controlled,
        "real": real,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
