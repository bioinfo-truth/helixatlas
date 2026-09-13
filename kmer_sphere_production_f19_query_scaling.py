"""Production F19 — query-time scaling verification (revealed dev).

Verifies that sphere-based direct k-mer naming is O(contig length), independent
of library size N: build ReferenceSphere libraries at N in {13, 50, 100, 200}
and time the naming of a fixed set of 795 cached unitigs at each N.

Prereg: docs/production-f19-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import gzip
import json
import re
import time
from collections import Counter
from pathlib import Path

from helixatlas_path.reference_sphere import ReferenceSphere

RESULT = Path("results/kmer_sphere_production_f19_query_scaling.json")
DATA_ROOT = Path("data/ncbi")
UNITIG_CACHE = Path("data/ncbi/production_f18_gut/unitigs_cache.json")

STRIDE = 7
N_QUERY = 795  # cap the number of contigs timed

GUT_PANEL = [
    ("GCF_000005845.2", "data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz"),
    ("GCF_000801165.1", "data/ncbi/production_e4_strains/GCF_000801165.1_genomic.fna.gz"),
    ("GCF_000732965.1", "data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz"),
    ("GCF_002224675.1", "data/ncbi/production_e4_strains/GCF_002224675.1_genomic.fna.gz"),
    ("GCF_014131755.1", "data/ncbi/production_f18_gut/GCF_014131755.1_genomic.fna.gz"),
    ("GCF_000012825.1", "data/ncbi/production_f18_gut/GCF_000012825.1_genomic.fna.gz"),
    ("GCF_000025985.1", "data/ncbi/production_f18_gut/GCF_000025985.1_genomic.fna.gz"),
    ("GCF_000154385.1", "data/ncbi/production_f18_gut/GCF_000154385.1_genomic.fna.gz"),
    ("GCF_000196555.1", "data/ncbi/production_f18_gut/GCF_000196555.1_genomic.fna.gz"),
    ("GCF_009731575.1", "data/ncbi/production_f18_gut/GCF_009731575.1_genomic.fna.gz"),
    ("GCF_900537995.1", "data/ncbi/production_f18_gut/GCF_900537995.1_genomic.fna.gz"),
    ("GCF_928721825.1", "data/ncbi/production_f18_gut/GCF_928721825.1_genomic.fna.gz"),
    ("GCF_025147765.1", "data/ncbi/production_f18_gut/GCF_025147765.1_genomic.fna.gz"),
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


def _scattered_panel(n: int) -> list[tuple[str, str]]:
    paths = sorted(
        str(p)
        for p in DATA_ROOT.glob("**/*.fna.gz")
        if "production_f3_metagenome" not in str(p)
        and "production_f2_mock" not in str(p)
        and "production_f18_gut" not in str(p)
    )
    seen: set[str] = set()
    out: list[tuple[str, str]] = []
    for p in paths:
        acc = _accession(Path(p).name)
        if acc not in seen:
            seen.add(acc)
            out.append((acc, p))
        if len(out) >= n:
            break
    return out


def _name_time(sphere: ReferenceSphere, contigs: list[str]) -> float:
    t0 = time.time()
    for u in contigs[:N_QUERY]:
        support: Counter = Counter()
        for enc in sphere.matched_encodings(u):
            for g in sphere.owners(enc):
                support[g] += 1
    return time.time() - t0


def run() -> dict:
    contigs = json.loads(UNITIG_CACHE.read_text())

    arms = {}
    for n in (13, 50, 100, 200):
        if n == 13:
            panel = GUT_PANEL
        else:
            panel = _scattered_panel(n)
        sphere = ReferenceSphere()
        t0 = time.time()
        for acc, path in panel:
            sphere.add_genome(_load(Path(path)), acc, STRIDE)
        build_s = time.time() - t0
        query_s = _name_time(sphere, contigs)
        arms[str(n)] = {
            "n_genomes": len(panel),
            "build_seconds": round(build_s, 2),
            "node_count": len(sphere),
            "query_seconds_795_contigs": round(query_s, 3),
        }
        print(json.dumps({str(n): arms[str(n)]}, indent=2), flush=True)

    payload = {
        "experiment": "production_f19_query_scaling",
        "qualification_claimed": False,
        "stride": STRIDE,
        "arms": arms,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
