"""Production F15 — int-keyed sphere (memory/time efficiency), revealed dev.

F14's string-keyed WeightedSphere timed out past ~100k reads.  F15 uses the
int-keyed de Bruijn unitig extraction (int_debruijn.int_unitigs, 2-bit packed
k-mers, rolling encode) to re-run the real-metagenome unitig extraction at
deeper samples and check whether >=500bp unitigs form.

Prereg: docs/production-f15-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
import time
from pathlib import Path

import numpy as np

from helixatlas_path.int_debruijn import int_unitigs

RESULT = Path("results/kmer_sphere_production_f15_int_sphere.json")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")

KMER = 20
MIN_SUPPORT = 2
MIN_UNITIG = 500
SEED = 7
SAMPLE_SIZES = [100_000, 300_000]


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
    all_reads = _reservoir(META_R1, max(SAMPLE_SIZES))
    arms = {}
    for n in SAMPLE_SIZES:
        reads = all_reads[:n]
        t0 = time.time()
        contigs = int_unitigs(reads, k=KMER, min_support=MIN_SUPPORT, min_len=MIN_UNITIG)
        elapsed = time.time() - t0
        arms[str(n)] = {
            "reads": len(reads),
            "seconds": round(elapsed, 1),
            "n_unitigs_ge_500": len(contigs),
            "max_unitig_length": max(len(c) for c in contigs) if contigs else 0,
            "median_unitig_length": int(np.median([len(c) for c in contigs])) if contigs else 0,
        }
        print(json.dumps({str(n): arms[str(n)]}, indent=2), flush=True)

    payload = {
        "experiment": "production_f15_int_sphere",
        "qualification_claimed": False,
        "kmer": KMER,
        "min_support": MIN_SUPPORT,
        "min_unitig": MIN_UNITIG,
        "arms": arms,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
