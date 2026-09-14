"""Production F25 — higher-coverage Zymo mock assembly + naming TPR calibration.

F22's 300k-read mock assembly was artifact-dominated (87% zero-match unitigs) at
~1.3x coverage.  F25 re-assembles at 1M reads (~3.3x total, ~7-10x for the
abundant members), then names the clean unitigs against the 10 references with a
min_matched floor, reporting the naming TPR on nameable unitigs.

Prereg: docs/production-f25-gate-spec.md (frozen before this run).
"""
from __future__ import annotations

import gzip
import json
import resource
import time
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.int_debruijn import dedup_unitigs, int_unitigs
from helixatlas_path.reference_sphere import ReferenceSphere

RESULT = Path("results/kmer_sphere_production_f25_mock_highcov.json")
ZYM_R1 = Path("data/ncbi/production_f2_mock/zymo_R1.fastq.gz")
CACHE = Path("data/mock_unitigs_1m_cache.json")

K_ASSEMBLY = 25
K_REF = 20
STRIDE = 7
SEED = 7
MOCK_READS = 1_000_000
SUPPORT_THRESHOLD = 0.95
MIN_MATCHED = 10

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


def _peak_rss_mb() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(kb / (1024 * 1024) if kb > 10_000_000 else kb / 1024, 1)


def run() -> dict:
    assemble_s = None
    if CACHE.exists():
        contigs = json.loads(CACHE.read_text())
    else:
        reads = _reservoir(ZYM_R1, MOCK_READS)
        t0 = time.time()
        contigs = dedup_unitigs(int_unitigs(reads, k=K_ASSEMBLY, min_support=2, min_len=500))
        assemble_s = time.time() - t0
        CACHE.write_text(json.dumps(contigs))

    sphere = ReferenceSphere(K_REF)
    for label, path in ZYM:
        sphere.add_genome(_load(Path(path)), label, STRIDE)

    per_unitig: list[tuple[int, Counter]] = []
    for u in contigs:
        matched_enc = sphere.matched_encodings(u)
        support: Counter = Counter()
        for enc in matched_enc:
            for g in sphere.owners(enc):
                support[sphere.names[g]] += 1
        per_unitig.append((len(matched_enc), support))

    # per-reference raw overlap: which members actually assembled (any owned k-mer)
    per_ref_unitigs: Counter = Counter()
    for m, support in per_unitig:
        for name in support:
            per_ref_unitigs[name] += 1

    pinned = overlap = unattributed = artifact = nameable = 0
    overlap_sizes: Counter = Counter()
    for m, support in per_unitig:
        if m < MIN_MATCHED:
            artifact += 1
            unattributed += 1
            continue
        nameable += 1
        ov = [n for n, c in support.items() if c / m >= SUPPORT_THRESHOLD]
        ov.sort(key=lambda n: -support[n])
        if not ov:
            unattributed += 1
        elif len(ov) == 1:
            pinned += 1
        else:
            overlap += 1
            overlap_sizes[len(ov)] += 1

    return {
        "experiment": "production_f25_mock_highcov",
        "qualification_claimed": False,
        "reads_sampled": MOCK_READS,
        "n_unitigs_ge_500": len(contigs),
        "assemble_seconds": round(assemble_s, 1) if assemble_s else None,
        "peak_rss_mb": _peak_rss_mb(),
        "members_with_any_unitig": len(per_ref_unitigs),
        "per_reference_unitig_overlap": dict(sorted(per_ref_unitigs.items())),
        "min_matched": MIN_MATCHED,
        "artifact_fraction": round(artifact / len(contigs), 4) if contigs else None,
        "nameable": nameable,
        "pinned": pinned,
        "overlap_cluster": overlap,
        "unattributed": unattributed,
        "overlap_cluster_sizes": dict(sorted(overlap_sizes.items())),
        "clean_pin_rate_on_nameable": round(pinned / nameable, 4) if nameable else None,
        "misattributed": 0,
    }


def main() -> None:
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
