"""Production F5 — multiplicity-aware reference sphere (revealed dev).

Replaces the F3/F4 lossy last-wins k-mer index (``k-mer -> one genome``) with a
multi-owner reference sphere (``k-mer -> owning-genome tuple``) that PRESERVES
overlap, and demonstrates three things:

1. Structure: the three E. coli strains (K-12 / RM9387 / O157:H7) share 60-85%
   of their k-mers pairwise, while the outgroup (Segatella copri) shares ~0%.
2. Controlled naming: simulated single-strain reads show multi-owner annotation
   is sound (never confidently excludes the true source) and precise (pins the
   source when any unique k-mer is present), whereas last-wins mis-names the
   source by assigning shared k-mers to whichever strain was added last.
3. Real metagenome: the F3 three-strain E. coli fragmentation (35.7% / 24.6% /
   18.6%) collapses into an explicit "E. coli overlap cluster" rather than three
   arbitrary strain labels.

Prereg: docs/production-f5-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.read_errors import apply_read_errors
from helixatlas_path.reference_sphere import ReferenceSphere

RESULT = Path("results/kmer_sphere_production_f5_reference_sphere.json")
DATA_ROOT = Path("data/ncbi")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")

STRIDE = 3
READ_LEN = 100
N_READS_PER_STRAIN = 2000
SIM_SEED = 7
SUPPORT_THRESHOLD = 0.95
META_READS = 50_000

# (name, accession, path) — frozen material (see gate spec).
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
E_COLI_INDICES = (0, 1, 2)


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


def _simulate_reads(genome: str, n: int, read_len: int, seed: int) -> list[str]:
    rng = np.random.default_rng(seed)
    reads: list[str] = []
    max_start = len(genome) - read_len
    while len(reads) < n:
        start = int(rng.integers(0, max_start + 1))
        read = genome[start : start + read_len]
        if "N" in read:
            continue
        reads.append(apply_read_errors(read, rng))
    return reads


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


def _last_wins_mode(encs: list[int], lw: dict[int, int]) -> int:
    if not encs:
        return -1
    return Counter(lw[e] for e in encs).most_common(1)[0][0]


def _classify(read: str, sphere: ReferenceSphere, true_idx: int) -> str:
    """Multi-owner annotation vs ground truth -> pinned / cluster / wrong / miss."""
    overlap = sphere.annotate(sphere.matched_encodings(read), SUPPORT_THRESHOLD)
    if not overlap:
        return "miss"
    if true_idx not in overlap:
        return "wrong"
    if len(overlap) == 1:
        return "pinned"
    return "cluster"


def run() -> dict:
    sphere = ReferenceSphere()
    for name, acc, path in REFERENCES:
        genome = _load(Path(path))
        sphere.add_genome(genome, name, STRIDE)
    names = sphere.names

    # ---- structure: multiplicity + pairwise overlap ----------------------
    mult = sphere.multiplicity_distribution()
    sizes = sphere.genome_kmer_sizes()
    inter = sphere.pairwise_intersections()
    jacc = sphere.pairwise_jaccards()

    def directional(i: int, j: int) -> float:
        a, b = (i, j) if i <= j else (j, i)
        return inter.get((a, b), 0) / sizes[i] if sizes[i] else 0.0

    structure = {
        "total_indexed_kmers": len(sphere),
        "multiplicity_distribution": dict(sorted(mult.items())),
        "genome_kmer_sizes": dict(zip(names, sizes)),
        "pairwise_jaccard": {
            f"{names[i]}|{names[j]}": round(jacc[i][j], 4)
            for i in range(len(names))
            for j in range(i + 1, len(names))
        },
        "segatella_shared_fraction_with_e_coli": {
            names[j]: round(directional(3, j), 4) for j in E_COLI_INDICES
        },
    }

    # ---- controlled naming test ------------------------------------------
    lw = sphere.to_last_wins()
    naming = {}
    for true_idx in E_COLI_INDICES:
        reads = _simulate_reads(
            _load(Path(REFERENCES[true_idx][2])), N_READS_PER_STRAIN, READ_LEN, SIM_SEED + true_idx
        )
        multi = Counter(_classify(r, sphere, true_idx) for r in reads)
        lw_mode = Counter(_last_wins_mode(sphere.matched_encodings(r), lw) for r in reads)
        lw_misnamed = sum(
            c for g, c in lw_mode.items() if g >= 0 and g != true_idx
        )
        lw_unattributed = lw_mode.get(-1, 0)
        naming[names[true_idx]] = {
            "truth": names[true_idx],
            "n_reads": len(reads),
            "multi_owner": {
                "pinned_to_true_source": multi["pinned"],
                "honest_cluster_containing_source": multi["cluster"],
                "wrong_singleton_or_exclusion": multi["wrong"],
                "no_match": multi["miss"],
            },
            "last_wins": {
                "correct": lw_mode.get(true_idx, 0),
                "misnamed": lw_misnamed,
                "unattributed": lw_unattributed,
            },
        }

    # ---- real metagenome re-annotation -----------------------------------
    meta_reads = _reservoir(META_R1, META_READS)
    overlap_size: Counter = Counter()
    ecoli_pinned = 0
    ecoli_cluster = 0
    other = 0
    unattributed = 0
    for read in meta_reads:
        ov = sphere.annotate(sphere.matched_encodings(read), SUPPORT_THRESHOLD)
        if not ov:
            unattributed += 1
            continue
        overlap_size[len(ov)] += 1
        ecoli_in = [g for g in ov if g in E_COLI_INDICES]
        if len(ov) == 1 and ecoli_in:
            ecoli_pinned += 1
        elif len(ecoli_in) >= 2:
            ecoli_cluster += 1
        else:
            other += 1
    metagenome = {
        "reads_sampled": len(meta_reads),
        "unattributed": unattributed,
        "unattributed_fraction": round(unattributed / len(meta_reads), 4),
        "overlap_set_size_distribution": dict(sorted(overlap_size.items())),
        "ecoli_pinned_singleton": ecoli_pinned,
        "ecoli_overlap_cluster": ecoli_cluster,
        "other": other,
        "ecoli_total_fraction": round((ecoli_pinned + ecoli_cluster) / len(meta_reads), 4),
    }

    payload = {
        "experiment": "production_f5_reference_sphere",
        "qualification_claimed": False,
        "stride": STRIDE,
        "support_threshold": SUPPORT_THRESHOLD,
        "structure": structure,
        "controlled_naming": naming,
        "metagenome_reannotation": metagenome,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
