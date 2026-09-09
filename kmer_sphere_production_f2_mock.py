"""Production F2 — mock community attribution (revealed dev).

Attributes real metagenomic reads (ZymoBIOMICS-style synthetic metagenome) to the
8 bacterial reference genomes via strand-aware k-mer matching, and recovers the
relative abundances to compare against the known equal composition (12% each of
the 8 bacteria; the 2 yeast at 2% each are outside this panel).

Prereg: none yet (F2 gate spec frozen after this first attribution sanity check).
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.occurrence_index import reverse_complement

RESULT = Path("results/kmer_sphere_production_f2_mock.json")

KMER = 20
N_KMERS_PER_REF = 500_000
SAMPLE_READS = 200_000

# 8 Zymo bacterial members: name -> accession
MEMBERS = [
    ("Escherichia coli", "GCF_000005845.2"),
    ("Pseudomonas aeruginosa", "GCF_000006765.1"),
    ("Salmonella enterica", "GCF_000006945.2"),
    ("Bacillus subtilis", "GCF_000009045.1"),
    ("Staphylococcus aureus", "GCF_000013425.1"),
    ("Listeria monocytogenes", "GCF_000196035.1"),
    ("Limosilactobacillus fermentum", "GCF_001742205.1"),
    ("Enterococcus faecalis", "GCF_000415325.2"),
    ("Saccharomyces cerevisiae", "GCF_000146045.2"),
    ("Cryptococcus neoformans", "GCF_000091045.1"),
]

MOCK_R1 = Path("data/ncbi/production_f2_mock/zymo_R1.fastq.gz")

_ENC = {"A": 0, "C": 1, "G": 2, "T": 3}


def _encode(kmer: str) -> int:
    v = 0
    for b in kmer:
        v = (v << 2) | _ENC[b]
    return v


def _find_fasta(accession: str) -> Path:
    for root in (
        Path("data/ncbi/v21k_qualification/refseq/bacteria"),
        Path("data/ncbi/production_f2_mock/refseq"),
    ):
        for p in root.rglob(f"{accession}*genomic.fna.gz"):
            return p
        for p in root.rglob(f"{accession}*.fna.gz"):
            return p
    raise FileNotFoundError(accession)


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


def _sample_kmers(genome: str, n: int) -> set[int]:
    stride = max(1, (len(genome) - KMER + 1) // n)
    out: set[int] = set()
    for i in range(0, len(genome) - KMER + 1, stride):
        km = genome[i : i + KMER]
        if set(km) <= set("ACGT"):
            out.add(_encode(km))
        if len(out) >= n:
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
    panels: list[tuple[str, set[int]]] = []
    for name, acc in MEMBERS:
        genome = _load(_find_fasta(acc))
        panels.append((name, _sample_kmers(genome, N_KMERS_PER_REF)))

    reads = _reservoir(MOCK_R1, SAMPLE_READS)
    counts: Counter = Counter()
    unattributed = 0
    for seq in reads:
        best = -1
        best_hits = 0
        for idx, (_name, kset) in enumerate(panels):
            hits = 0
            for s in (seq, reverse_complement(seq)):
                for i in range(len(s) - KMER + 1):
                    km = s[i : i + KMER]
                    if set(km) <= set("ACGT") and _encode(km) in kset:
                        hits += 1
            if hits > best_hits:
                best_hits = hits
                best = idx
        if best >= 0 and best_hits > 0:
            counts[best] += 1
        else:
            unattributed += 1

    total = sum(counts.values())
    abundances = {
        MEMBERS[i][0]: {"reads": counts.get(i, 0), "fraction": round(counts.get(i, 0) / total, 4) if total else 0.0}
        for i in range(len(MEMBERS))
    }
    payload = {
        "experiment": "production_f2_mock",
        "qualification_claimed": False,
        "reads_sampled": len(reads),
        "attributed": total,
        "unattributed": unattributed,
        "theoretical_fraction": 0.125,  # 8 bacteria at 12% of total = 12.5% of bacteria
        "abundances": abundances,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
