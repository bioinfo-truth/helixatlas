"""Production F4 — reference-free strain resolution + annotation (revealed dev).

On the real metagenome: (1) build a strand-aware k-mer coverage distribution
WITHOUT any reference panel, cluster distinct coverage levels into candidate
strains, and report the reference-free abundance profile; (2) as a separate
annotation step, match each resolved strain's k-mers against the 200-genome
panel and report annotation rate + quality.

Prereg: docs/production-f4-gate-spec.md (written before this run).
"""

from __future__ import annotations

import gzip
import json
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.occurrence_index import reverse_complement

RESULT = Path("results/kmer_sphere_production_f4_strain_resolution.json")
DATA_ROOT = Path("data/ncbi")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")

KMER = 20
N_PANEL = 200
N_KMERS_PER_REF = 40_000
SAMPLE_READS = 200_000
N_ANNOTATE = 500  # sample k-mers per strain for annotation

_ENC = {"A": 0, "C": 1, "G": 2, "T": 3}


def _encode(kmer: str) -> int:
    v = 0
    for b in kmer:
        v = (v << 2) | _ENC[b]
    return v


def _accession(name: str) -> str:
    m = re.match(r"(GC[AF]_\d+\.\d+)", name)
    return m.group(1) if m else name


def _load(path: Path) -> str:
    seqs = []
    name = None
    buf = []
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


def _panel() -> tuple[dict[int, int], list[str]]:
    paths = sorted(
        p
        for p in DATA_ROOT.glob("**/*.fna.gz")
        if "production_f3_metagenome" not in str(p)
        and "production_f2_mock" not in str(p)
    )
    seen = set()
    chosen = []
    for p in paths:
        acc = _accession(p.name)
        if acc not in seen:
            seen.add(acc)
            chosen.append(p)
        if len(chosen) >= N_PANEL:
            break
    index = {}
    for gi, path in enumerate(chosen):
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
    return index, [_accession(p.name) for p in chosen]


def _reservoir(path: Path, k: int) -> list[str]:
    rng = np.random.default_rng(7)
    res = []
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
    panel_index, panel_names = _panel()
    reads = _reservoir(META_R1, SAMPLE_READS)

    # reference-free coverage distribution
    coverage: Counter = Counter()
    for seq in reads:
        for s in (seq, reverse_complement(seq)):
            for i in range(len(s) - KMER + 1):
                km = s[i : i + KMER]
                if set(km) <= set("ACGT"):
                    coverage[_encode(km)] += 1

    # log2 coverage bins -> candidate strains
    bins: Counter = Counter()
    for kmer, cov in coverage.items():
        if cov >= 1:
            bins[int(math.log2(cov))] += 1
    strains = sorted(bins.items())  # (log2_bin, kmer_count)

    # annotation: for each coverage bin, sample k-mers and match to panel
    bin_kmers: dict[int, list[int]] = {}
    for kmer, cov in coverage.items():
        b = int(math.log2(cov)) if cov >= 1 else 0
        if b not in bin_kmers:
            bin_kmers[b] = []
        if len(bin_kmers[b]) < N_ANNOTATE:
            bin_kmers[b].append(kmer)

    strain_report = []
    for b, count in strains:
        kmers = bin_kmers.get(b, [])
        match_counter: Counter = Counter()
        for km in kmers:
            g = panel_index.get(km)
            if g is not None:
                match_counter[g] += 1
        top_g, top_hits = match_counter.most_common(1)[0] if match_counter else (-1, 0)
        strain_report.append(
            {
                "log2_coverage": b,
                "coverage_range": f"{2**b}-{2**(b+1)-1}x",
                "kmer_count": count,
                "annotated": top_g >= 0,
                "top_reference": panel_names[top_g] if top_g >= 0 else None,
                "annotation_quality": round(top_hits / len(kmers), 4) if kmers else 0.0,
            }
        )

    annotated_strains = sum(1 for s in strain_report if s["annotated"])
    payload = {
        "experiment": "production_f4_strain_resolution",
        "qualification_claimed": False,
        "reads_sampled": len(reads),
        "distinct_kmers": len(coverage),
        "n_candidate_strains": len(strains),
        "reference_free_abundance": [
            {"log2_coverage": b, "kmer_count": c, "kmer_fraction": round(c / len(coverage), 4)}
            for b, c in strains
        ],
        "strains": strain_report,
        "annotation_rate": round(annotated_strains / len(strains), 4) if strains else 0.0,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
