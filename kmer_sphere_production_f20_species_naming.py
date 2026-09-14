"""Production F20 — species-level gut naming (revealed dev).

F18's panel had 1 representative per genus (genus-level naming).  F20 adds 33
species across the major gut genera and re-runs cluster naming on the cached 795
unitigs, aiming for species-level resolution.

Prereg: docs/production-f20-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans

from helixatlas_path.composition import tetranucleotide_frequency
from helixatlas_path.reference_sphere import ReferenceSphere

RESULT = Path("results/kmer_sphere_production_f20_species_naming.json")
UNITIG_CACHE = Path("data/ncbi/production_f18_gut/unitigs_cache.json")
F18_GUT = Path("data/ncbi/production_f18_gut")
F19_GUT = Path("data/ncbi/production_f19_gut")

K_CLUSTERS = 8
SEED = 7
STRIDE = 7

# F18 panel (13)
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

# F19 species (33): (label, accession)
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


def run() -> dict:
    sphere = ReferenceSphere()
    for label, path in BASE:
        sphere.add_genome(_load(Path(path)), label, STRIDE)
    for label, acc in F19:
        sphere.add_genome(_load(F19_GUT / f"{acc}_genomic.fna.gz"), label, STRIDE)

    contigs = json.loads(UNITIG_CACHE.read_text())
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
            for enc in sphere.matched_encodings(u):
                matched += 1
                for g in sphere.owners(enc):
                    support[g] += 1
        top = [
            {"genome": sphere.names[g], "support": round(c2 / matched, 4)}
            for g, c2 in support.most_common(3)
        ] if matched else []
        bins.append({
            "cluster": c,
            "n_unitigs": len(members),
            "mean_gc": round(float(np.mean(gc)), 4) if gc else None,
            "top_matches": top,
        })

    payload = {
        "experiment": "production_f20_species_naming",
        "qualification_claimed": False,
        "panel_genomes": len(BASE) + len(F19),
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
