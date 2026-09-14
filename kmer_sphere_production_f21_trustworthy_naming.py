"""Production F21 — trustworthy naming: overlap report + Zymo mock calibration.

Two parts:
(b) report the multi-owner OVERLAP SET (support>=0.95) + support distribution for
    each cluster, instead of a single forced top-match;
(c) calibrate the naming's true-positive rate on the Zymo mock community
    (known 8 bacteria + 2 yeast) — assemble the mock, name against the 10
    references, and report pinned / ambiguous / unattributed unitigs.

Prereg: docs/production-f21-gate-spec.md (frozen before this run).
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

RESULT = Path("results/kmer_sphere_production_f21_trustworthy_naming.json")
UNITIG_CACHE = Path("data/ncbi/production_f18_gut/unitigs_cache.json")
F18_GUT = Path("data/ncbi/production_f18_gut")
F19_GUT = Path("data/ncbi/production_f19_gut")
ZYM_R1 = Path("data/ncbi/production_f2_mock/zymo_R1.fastq.gz")

K = 25
STRIDE = 7
SUPPORT_THRESHOLD = 0.95
SEED = 7
K_CLUSTERS = 8
MOCK_READS = 300_000

# 46-genome gut panel (same as F20)
BASE = [
    ("Escherichia_coli_K12", "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz"),
    ("Escherichia_coli_RM9387", "data/ncbi/production_e4_strains/GCF_000801165.1_genomic.fna.gz"),
    ("Escherichia_coli_O157", "data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz"),
    ("Segatella_copri", "data/ncbi/production_e4_strains/GCF_002224675.1_genomic.fna.gz"),
    ("Bacteroides_thetaiotaomicron", str(F18_GUT / "GCF_014131755.1_genomic.fna.gz")),
    ("Phocaeicola_vulgatus", str(F18_GUT / "GCF_000012825.1_genomic.fna.gz")),
    ("Bacteroides_fragilis", str(F18_GUT / "GCF_000025985.1_genomic.fna.gz")),
    ("Faecalibacterium_prausnitzii", str(F18_GUT / "GCF_000154385.1_genomic.fna.gz")),
    ("Bifidobacterium_longum", str(F18_GUT / "GCF_000196555.1_genomic.fna.gz")),
    ("Akkermansia_muciniphila", str(F18_GUT / "GCF_009731575.1_genomic.fna.gz")),
    ("Roseburia_intestinalis", str(F18_GUT / "GCF_900537995.1_genomic.fna.gz")),
    ("Ruminococcus_bromii", str(F18_GUT / "GCF_928721825.1_genomic.fna.gz")),
    ("Blautia_obeum", str(F18_GUT / "GCF_025147765.1_genomic.fna.gz")),
]
F19 = [
    ("Bacteroides_uniformis", "GCF_044361425.1"), ("Bacteroides_ovatus", "GCF_001314995.1"),
    ("Bacteroides_caccae", "GCF_018292205.1"), ("Bacteroides_dorei", "GCF_013009555.1"),
    ("Bacteroides_cellulosilyticus", "GCF_018292125.1"), ("Bacteroides_xylanisolvens", "GCF_018289135.1"),
    ("Bacteroides_coprocola", "GCF_041333015.1"), ("Bacteroides_stercoris", "GCF_000154525.1"),
    ("Bifidobacterium_adolescentis", "GCF_000010425.1"), ("Bifidobacterium_bifidum", "GCF_001025135.1"),
    ("Bifidobacterium_breve", "GCF_001025175.1"), ("Bifidobacterium_pseudocatenulatum", "GCF_001025215.1"),
    ("Bifidobacterium_animalis", "GCF_000022965.1"),
    ("Alistipes_putredinis", "GCF_000154465.1"), ("Alistipes_finegoldii", "GCF_027677115.1"),
    ("Alistipes_onderdonkii", "GCF_006542645.1"),
    ("Parabacteroides_distasonis", "GCF_018279895.1"), ("Parabacteroides_merdae", "GCF_900445495.1"),
    ("Eubacterium_rectale", "GCF_022453685.1"), ("Eubacterium_eligens", "GCF_000146185.1"),
    ("Eubacterium_hallii", "GCF_018140635.1"),
    ("Dorea_longicatena", "GCF_025150085.1"), ("Dorea_formicigenerans", "GCF_025150245.1"),
    ("Coprococcus_comes", "GCF_025149785.1"), ("Coprococcus_eutactus", "GCF_025149915.1"),
    ("Roseburia_hominis", "GCF_000225345.1"), ("Roseburia_inulinivorans", "GCF_020731525.1"),
    ("Ruminococcus_gnavus", "GCF_009831375.1"), ("Ruminococcus_torques", "GCF_044591705.1"),
    ("Blautia_hydrogenotrophica", "GCF_034356035.1"), ("Blautia_wexlerae", "GCF_025148125.1"),
    ("Prevotella_buccae", "GCF_000184945.1"), ("Prevotella_intermedia", "GCF_001953955.1"),
]

# Zymo mock 10 members (known composition)
ZYM = [
    ("Escherichia_coli", "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz"),
    ("Pseudomonas_aeruginosa", "data/ncbi/production_f2_mock/refseq/GCF_000006765.1.fna.gz"),
    ("Salmonella_enterica", "data/ncbi/production_f2_mock/refseq/GCF_000006945.2.fna.gz"),
    ("Bacillus_subtilis", "data/ncbi/production_f2_mock/refseq/GCF_000009045.1.fna.gz"),
    ("Staphylococcus_aureus", "data/ncbi/production_f2_mock/refseq/GCF_000013425.1.fna.gz"),
    ("Listeria_monocytogenes", "data/ncbi/production_f2_mock/refseq/GCF_000196035.1.fna.gz"),
    ("Limosilactobacillus_fermentum", "data/ncbi/production_f2_mock/refseq/GCF_001742205.1.fna.gz"),
    ("Enterococcus_faecalis", "data/ncbi/production_f2_mock/refseq/GCF_000415325.2.fna.gz"),
    ("Saccharomyces_cerevisiae", "data/ncbi/production_f2_mock/refseq/GCF_000146045.2.fna.gz"),
    ("Cryptococcus_neoformans", "data/ncbi/production_f2_mock/refseq/GCF_000091045.1.fna.gz"),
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


def _overlap_set(sphere: ReferenceSphere, unitig: str) -> tuple:
    """Genomes with support >= threshold (the multi-owner overlap set)."""
    support: Counter = Counter()
    matched = 0
    for enc in sphere.matched_encodings(unitig):
        matched += 1
        for g in sphere.owners(enc):
            support[g] += 1
    if matched == 0:
        return ()
    return tuple(
        sorted(g for g, c in support.items() if c / matched >= SUPPORT_THRESHOLD)
    )


def _gc(seq: str) -> float:
    n = sum(1 for b in seq if b in "GC")
    d = sum(1 for b in seq if b in "ACGT")
    return n / d if d else 0.0


def part_b() -> dict:
    """Overlap-cluster naming on the 795 cached unitigs (46-genome panel)."""
    sphere = ReferenceSphere()
    for label, path in BASE:
        sphere.add_genome(_load(Path(path)), label, STRIDE)
    for label, acc in F19:
        sphere.add_genome(_load(F19_GUT / f"{acc}_genomic.fna.gz"), label, STRIDE)

    contigs = json.loads(UNITIG_CACHE.read_text())
    vecs = np.asarray([tetranucleotide_frequency(u) for u in contigs])
    km = KMeans(n_clusters=K_CLUSTERS, n_init=10, random_state=SEED).fit(vecs)

    bins = []
    for c in range(km.n_clusters):
        members = [contigs[i] for i in range(len(contigs)) if km.labels_[i] == c]
        # per-unitig overlap set -> aggregate (how many unitigs pinned vs ambiguous)
        singleton = Counter()
        ambiguous = 0
        unattributed = 0
        for u in members:
            ov = _overlap_set(sphere, u)
            if not ov:
                unattributed += 1
            elif len(ov) == 1:
                singleton[sphere.names[ov[0]]] += 1
            else:
                ambiguous += 1
        bins.append({
            "cluster": c,
            "n_unitigs": len(members),
            "mean_gc": round(float(np.mean([_gc(u) for u in members])), 4),
            "pinned_to": {k: v for k, v in singleton.most_common(3)},
            "ambiguous_overlap_unitigs": ambiguous,
            "unattributed_unitigs": unattributed,
        })
    return {"n_clusters": km.n_clusters, "bins": bins}


def part_c() -> dict:
    """Zymo mock calibration: assemble 300k reads, name against 10 members."""
    sphere = ReferenceSphere()
    for label, path in ZYM:
        sphere.add_genome(_load(Path(path)), label, STRIDE)

    reads = _reservoir(ZYM_R1, MOCK_READS)
    contigs = dedup_unitigs(int_unitigs(reads, k=K, min_support=2, min_len=500))

    pinned = Counter()
    ambiguous = 0
    unattributed = 0
    for u in contigs:
        ov = _overlap_set(sphere, u)
        if not ov:
            unattributed += 1
        elif len(ov) == 1:
            pinned[sphere.names[ov[0]]] += 1
        else:
            ambiguous += 1

    total = len(contigs)
    return {
        "n_unitigs_ge_500": total,
        "pinned_singleton": sum(pinned.values()),
        "ambiguous_overlap": ambiguous,
        "unattributed": unattributed,
        "pinned_fraction": round(sum(pinned.values()) / total, 4) if total else 0.0,
        "pinned_member_distribution": dict(pinned.most_common()),
    }


def run() -> dict:
    payload = {
        "experiment": "production_f21_trustworthy_naming",
        "qualification_claimed": False,
        "support_threshold": SUPPORT_THRESHOLD,
        "part_b_overlap_naming": part_b(),
        "part_c_zymo_calibration": part_c(),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
