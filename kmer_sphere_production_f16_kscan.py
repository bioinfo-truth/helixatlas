"""Production F16 — k scan + output dedup (revealed dev).

F15 showed int-keying reaches the depth needed.  F16 scans k in {20, 25, 31} to
measure the larger-k effect (fewer spurious/cross-species branches -> longer
unitigs), and deduplicates forward/reverse-complement unitig pairs so counts are
unique loci.

Note: the "read-level canonical collapse" tentatively planned in the gate spec
was tested and found WRONG (per-read min(read, RC) is strand-inconsistent across
overlapping reads); the correct canonical de Bruijn graph is BCALM-style
(per-k-mer oriented), deferred.  Output dedup gives the same unique-locus answer
without the memory saving.

Prereg: docs/production-f16-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
import time
from pathlib import Path

import numpy as np

from helixatlas_path.int_debruijn import dedup_unitigs, int_unitigs

RESULT = Path("results/kmer_sphere_production_f16_kscan.json")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")

MIN_SUPPORT = 2
MIN_UNITIG = 500
SEED = 7
SAMPLE = 200_000
K_SCAN = [20, 25, 31]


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
    reads = _reservoir(META_R1, SAMPLE)
    arms = {}
    for k in K_SCAN:
        t0 = time.time()
        contigs = dedup_unitigs(
            int_unitigs(reads, k=k, min_support=MIN_SUPPORT, min_len=MIN_UNITIG)
        )
        elapsed = time.time() - t0
        lengths = sorted(len(c) for c in contigs)
        arms[str(k)] = {
            "reads": len(reads),
            "seconds": round(elapsed, 1),
            "n_unique_unitigs_ge_500": len(contigs),
            "max_unitig_length": lengths[-1] if lengths else 0,
            "median_unitig_length": int(np.median(lengths)) if lengths else 0,
        }
        print(json.dumps({str(k): arms[str(k)]}, indent=2), flush=True)

    payload = {
        "experiment": "production_f16_kscan",
        "qualification_claimed": False,
        "min_support": MIN_SUPPORT,
        "min_unitig": MIN_UNITIG,
        "sample_reads": SAMPLE,
        "arms": arms,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
