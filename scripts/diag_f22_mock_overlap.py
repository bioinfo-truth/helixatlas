"""Diagnose F22's negative result: which mock members match the assembled unitigs.

For each of the 10 Zymo references, report how many of the 63 mock unitigs have
ANY indexed k-mer owned by that reference (raw overlap, no support threshold),
plus the per-reference total matched k-mer count.  This separates "wrong
threshold" from "genuinely zero k-mer overlap" (strain/reference mismatch or
junk assembly).
"""
from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

from helixatlas_path.reference_sphere import ReferenceSphere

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
STRIDE = 7
CACHE = Path("data/mock_unitigs_cache.json")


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


def main() -> None:
    sphere = ReferenceSphere()
    for label, path in ZYM:
        seq = _load(Path(path))
        sphere.add_genome(seq, label, STRIDE)

    sizes = sphere.genome_kmer_sizes()
    for gi, (label, _path) in enumerate(ZYM):
        print(f"{label:32s} indexed kmers={sizes[gi]:>8d}", flush=True)

    contigs = json.loads(CACHE.read_text())
    print(f"\n{len(contigs)} unitigs", flush=True)

    per_genome_unitigs = Counter()
    per_genome_kmers = Counter()
    per_unitig = []
    for u in contigs:
        matched = sphere.matched_encodings(u)
        owners_tally = Counter()
        for enc in matched:
            for g in sphere.owners(enc):
                owners_tally[g] += 1
        per_unitig.append((len(matched), dict(owners_tally)))
        for g in owners_tally:
            per_genome_unitigs[g] += 1
            per_genome_kmers[g] += owners_tally[g]

    print("\nper-reference raw overlap (unitigs with ANY owned k-mer):")
    for gi, label in enumerate(sphere.names):
        print(f"  {label:32s} unitigs={per_genome_unitigs[gi]:3d}  matched_kmers={per_genome_kmers[gi]:7d}", flush=True)

    print("\nunitig-level detail (n_matched, support per reference):")
    for i, (n, tally) in enumerate(per_unitig):
        top = {sphere.names[g]: c for g, c in sorted(tally.items(), key=lambda kv: -kv[1])[:3]}
        print(f"  u{i:02d} len={len(contigs[i]):4d} matched={n:4d} top={top}", flush=True)


if __name__ == "__main__":
    main()
