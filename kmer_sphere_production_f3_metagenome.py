"""Production F3 — real metagenome attribution (revealed dev).

Attributes a real metagenomic sample to a reference panel built from the
already-downloaded genomes in data/ncbi (species-level references), via
strand-aware k-mer matching, and reports the top organisms + unattributed
fraction.  A high unattributed fraction is expected (the panel is not a
curated metagenome database; see F2 G2 finding).

Prereg: docs/production-f3-gate-spec.md (written before this run).
"""

from __future__ import annotations

import gzip
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.occurrence_index import reverse_complement

RESULT = Path("results/kmer_sphere_production_f3_metagenome.json")
DATA_ROOT = Path("data/ncbi")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")

KMER = 20
N_PANEL = 200
N_KMERS_PER_REF = 40_000
SAMPLE_READS = 200_000

_ENC = {"A": 0, "C": 1, "G": 2, "T": 3}


def _encode(kmer: str) -> int:
    v = 0
    for b in kmer:
        v = (v << 2) | _ENC[b]
    return v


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


def _accession(name: str) -> str:
    m = re.match(r"(GC[AF]_\d+\.\d+)", name)
    return m.group(1) if m else name


def _panel_genomes() -> list[Path]:
    paths = sorted(
        p
        for p in DATA_ROOT.glob("**/*.fna.gz")
        if "production_f3_metagenome" not in str(p)
        and "production_f2_mock" not in str(p)
    )
    # dedupe by accession, then take the first N_PANEL
    seen = set()
    out = []
    for p in paths:
        acc = _accession(p.name)
        if acc not in seen:
            seen.add(acc)
            out.append(p)
        if len(out) >= N_PANEL:
            break
    return out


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
    panel = _panel_genomes()
    # build combined k-mer -> genome index (last-wins for cross-species shared)
    index: dict[int, int] = {}
    names = [_accession(p.name) for p in panel]
    for gi, path in enumerate(panel):
        genome = _load(path)
        stride = max(1, (len(genome) - KMER + 1) // N_KMERS_PER_REF)
        added = 0
        for i in range(0, len(genome) - KMER + 1, stride):
            km = genome[i : i + KMER]
            if set(km) <= set("ACGT"):
                index[_encode(km)] = gi
                added += 1
            if added >= N_KMERS_PER_REF:
                break

    reads = _reservoir(META_R1, SAMPLE_READS)
    hits: Counter = Counter()
    unattributed = 0
    for seq in reads:
        best = -1
        best_hits = 0
        local = Counter()
        for s in (seq, reverse_complement(seq)):
            for i in range(len(s) - KMER + 1):
                km = s[i : i + KMER]
                if set(km) <= set("ACGT"):
                    g = index.get(_encode(km))
                    if g is not None:
                        local[g] += 1
        if local:
            best = local.most_common(1)[0][0]
            best_hits = local[best]
        if best >= 0:
            hits[best] += 1
        else:
            unattributed += 1

    total = sum(hits.values())
    top = sorted(hits.items(), key=lambda x: -x[1])[:20]
    payload = {
        "experiment": "production_f3_metagenome",
        "qualification_claimed": False,
        "panel_genomes": len(panel),
        "reads_sampled": len(reads),
        "attributed": total,
        "unattributed": unattributed,
        "unattributed_fraction": round(unattributed / len(reads), 4),
        "top_organisms": [
            {"accession": names[gi], "reads": cnt, "fraction": round(cnt / total, 4)}
            for gi, cnt in top
        ],
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
