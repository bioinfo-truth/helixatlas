"""Production F22 — naming threshold sweep on the Zymo mock (revealed dev).

F21 showed the 0.95 commit threshold under-attributes naming (17.5% pinned on a
closed mock).  F22 sweeps the support threshold on the same mock and reports
pinned / ambiguous / unattributed at each, to find the sweet spot.

Prereg: docs/production-f22-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.int_debruijn import dedup_unitigs, int_unitigs
from helixatlas_path.reference_sphere import ReferenceSphere

RESULT = Path("results/kmer_sphere_production_f22_threshold_sweep.json")
ZYM_R1 = Path("data/ncbi/production_f2_mock/zymo_R1.fastq.gz")
MOCK_CACHE = Path("data/mock_unitigs_cache.json")  # local (data/ is a real dir; subdirs are symlinks)

K = 25
STRIDE = 7
SEED = 7
MOCK_READS = 300_000
THRESHOLDS = [0.5, 0.6, 0.7, 0.8, 0.9, 0.95]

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


def run() -> dict:
    if MOCK_CACHE.exists():
        contigs = json.loads(MOCK_CACHE.read_text())
    else:
        reads = _reservoir(ZYM_R1, MOCK_READS)
        contigs = dedup_unitigs(int_unitigs(reads, k=K, min_support=2, min_len=500))
        MOCK_CACHE.write_text(json.dumps(contigs))

    sphere = ReferenceSphere()
    for label, path in ZYM:
        sphere.add_genome(_load(Path(path)), label, STRIDE)

    # precompute per-unitig support (independent of threshold)
    per_unitig = []
    for u in contigs:
        support: Counter = Counter()
        matched = 0
        for enc in sphere.matched_encodings(u):
            matched += 1
            for g in sphere.owners(enc):
                support[g] += 1
        per_unitig.append((matched, support))

    sweep = {}
    for thr in THRESHOLDS:
        pinned = ambiguous = unattributed = 0
        members: Counter = Counter()
        for matched, support in per_unitig:
            if matched == 0:
                unattributed += 1
                continue
            ov = [g for g, c in support.items() if c / matched >= thr]
            if not ov:
                unattributed += 1
            elif len(ov) == 1:
                pinned += 1
                members[sphere.names[ov[0]]] += 1
            else:
                ambiguous += 1
        total = len(contigs)
        sweep[str(thr)] = {
            "pinned": pinned,
            "pinned_fraction": round(pinned / total, 4),
            "ambiguous": ambiguous,
            "unattributed": unattributed,
            "members_detected": len(members),
        }

    payload = {
        "experiment": "production_f22_threshold_sweep",
        "qualification_claimed": False,
        "n_unitigs_ge_500": len(contigs),
        "sweep": sweep,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
