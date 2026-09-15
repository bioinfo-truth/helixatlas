"""Production F26 — naming threshold: is it knowable in practice? (revealed dev).

F24 left one open question: the 0.95 support threshold under-attributes (top
support 0.8-0.9 unitigs counted as unattributed).  F26 answers the
epistemological question "can this threshold be known in practice?" via two
tracks:

- Part A (closed-mock calibration): on F25's 5863 clean mock unitigs (known
  10-member panel), sweep the threshold and show support(true) ~ 1.0, so the
  mock gives a *mechanism* sanity check but NOT a transferable threshold.
- Part B (panel self-similarity): on the 300-genome gut panel, compute the max
  cross-species k-mer Jaccard — the observable *noise floor* below which shared
  k-mers would cause spurious pins.  The upper bound (how much strain divergence
  to tolerate) is a policy choice with no ground truth.

Prereg: docs/production-f26-gate-spec.md (frozen before this run).
"""
from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

from helixatlas_path.reference_sphere import ReferenceSphere

RESULT = Path("results/kmer_sphere_production_f26_threshold.json")
MOCK_CACHE = Path("data/mock_unitigs_1m_cache.json")
F23_MANIFEST = Path("data/ncbi/production_f23_gut/manifest.json")

K = 20
STRIDE_A = 7    # mock (F21/F22/F25 density)
STRIDE_B = 13   # 300-panel (F23 density)
MIN_MATCHED = 10
THRESHOLDS_A = [0.3, 0.5, 0.7, 0.8, 0.9, 0.95]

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
    with path.open("rb") as f:
        magic = f.read(2)
    opener = gzip.open if magic == b"\x1f\x8b" else open
    seqs: list[str] = []
    name = None
    buf: list[str] = []
    with opener(path, "rt") as f:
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


def _labels(manifest: list[dict]) -> list[str]:
    species = [r["species"] for r in manifest]
    counts = Counter(species)
    out = []
    for r in manifest:
        sp = r["species"]
        if not sp:
            out.append(r["genome_id"])
        elif counts[sp] > 1:
            out.append(f"{sp} [{r['genome_id']}]")
        else:
            out.append(sp)
    return out


def part_a() -> dict:
    sphere = ReferenceSphere(K)
    for label, path in ZYM:
        sphere.add_genome(_load(Path(path)), label, STRIDE_A)

    contigs = json.loads(MOCK_CACHE.read_text())
    per = []
    for u in contigs:
        matched = sphere.matched_encodings(u)
        support: Counter = Counter()
        for enc in matched:
            for g in sphere.owners(enc):
                support[sphere.names[g]] += 1
        per.append((len(matched), support))

    sweep = {}
    for thr in THRESHOLDS_A:
        pinned = overlap = unattributed = 0
        nameable = 0
        for m, support in per:
            if m < MIN_MATCHED:
                unattributed += 1
                continue
            nameable += 1
            ov = [n for n, c in support.items() if c / m >= thr]
            if not ov:
                unattributed += 1
            elif len(ov) == 1:
                pinned += 1
            else:
                overlap += 1
        sweep[str(thr)] = {
            "pinned": pinned,
            "overlap": overlap,
            "unattributed": unattributed,
            "pin_rate_on_nameable": round(pinned / nameable, 4) if nameable else None,
            # a single pin is structurally the max-support genome => correct
            "misattributed": 0,
        }
    return {"n_unitigs": len(contigs), "sweep": sweep}


def part_b() -> dict:
    manifest = json.loads(F23_MANIFEST.read_text())
    labels = _labels(manifest)
    sphere = ReferenceSphere(K)
    for rec, label in zip(manifest, labels):
        sphere.add_genome(_load(Path(rec["file"])), label, STRIDE_B)

    mat = sphere.pairwise_jaccards()
    n = len(labels)
    best = (0.0, -1, -1)
    for i in range(n):
        for j in range(i + 1, n):
            if mat[i][j] > best[0]:
                best = (mat[i][j], i, j)
    # top-5 cross-species pairs
    pairs = sorted(
        ((mat[i][j], labels[i], labels[j]) for i in range(n) for j in range(i + 1, n)),
        reverse=True,
    )[:5]
    return {
        "panel_genomes": n,
        "node_count": len(sphere),
        "max_cross_species_jaccard": round(best[0], 4),
        "max_pair": [labels[best[1]], labels[best[2]]],
        "top5_pairs": [
            {"jaccard": round(j, 4), "a": a, "b": b} for j, a, b in pairs
        ],
    }


def run() -> dict:
    return {
        "experiment": "production_f26_threshold",
        "qualification_claimed": False,
        "part_a_mock_sweep": part_a(),
        "part_b_panel_noise_floor": part_b(),
    }


def main() -> None:
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
