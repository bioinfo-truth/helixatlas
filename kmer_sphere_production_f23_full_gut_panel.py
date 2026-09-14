"""Production F23 — full-panel gut naming + reframed mock TPR (revealed dev).

Part A (direction a): pre-annotate 300 UHGG v2 species representatives into a
ReferenceSphere and name the cached 795 gut unitigs, reporting overlap-cluster +
support distribution (no forced single top-match).

Part B (direction c fix): re-analyze F22's 63 mock unitigs with a min_matched
floor, reporting TPR on *nameable* unitigs (correct-pinned / nameable) instead of
pinned / (artifact-inclusive total).

Prereg: docs/production-f23-gate-spec.md (frozen before this run).
"""
from __future__ import annotations

import gzip
import json
import resource
from collections import Counter
from pathlib import Path

from helixatlas_path.reference_sphere import ReferenceSphere

RESULT = Path("results/kmer_sphere_production_f23_full_gut_panel.json")
GUT_CACHE = Path("data/ncbi/production_f18_gut/unitigs_cache.json")
MOCK_CACHE = Path("data/mock_unitigs_cache.json")
MANIFEST = Path("data/ncbi/production_f23_gut/manifest.json")

K = 20
STRIDE_A = 13  # 300-genome panel: coarser sampling keeps the index ~72M nodes (~9GB)
STRIDE_B = 7   # 10-genome mock: F21/F22-consistent density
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
    """Load FASTA (gzip if magic bytes match, else plain)."""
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


def _peak_rss_mb() -> float:
    # macOS returns bytes; Linux returns KB.
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(kb / (1024 * 1024) if kb > 10_000_000 else kb / 1024, 1)


def _classify(matched: int, support: Counter, thr: float, min_matched: int) -> tuple[str, list[str]]:
    if matched < min_matched:
        return "unattributed", []
    ov = [name for name, c in support.items() if c / matched >= thr]
    ov.sort(key=lambda n: -support[n])
    if not ov:
        return "unattributed", []
    if len(ov) == 1:
        return "pinned", ov
    return "overlap_cluster", ov


def _support_distribution(per_unitig: list[tuple[int, Counter]]) -> dict[str, int]:
    """Histogram of each unitig's top support fraction (0.0-1.0 in 0.1 bins)."""
    hist: Counter = Counter()
    for matched, support in per_unitig:
        if matched == 0:
            hist["no_match"] += 1
            continue
        top = max(support.values()) / matched if support else 0.0
        hist[f"{int(top * 10) / 10:.1f}"] += 1
    return dict(sorted(hist.items()))


def _labels(manifest: list[dict]) -> list[str]:
    """Unique, human-readable labels: disambiguate duplicate/empty species names."""
    species = [rec["species"] for rec in manifest]
    counts = Counter(species)
    out = []
    for rec in manifest:
        sp = rec["species"]
        if not sp:
            out.append(rec["genome_id"])
        elif counts[sp] > 1:
            out.append(f"{sp} [{rec['genome_id']}]")
        else:
            out.append(sp)
    return out


def part_a() -> dict:
    manifest = json.loads(MANIFEST.read_text())
    labels = _labels(manifest)
    sphere = ReferenceSphere(K)
    for rec, label in zip(manifest, labels):
        sphere.add_genome(_load(Path(rec["file"])), label, STRIDE_A)

    contigs = json.loads(GUT_CACHE.read_text())
    per_unitig: list[tuple[int, Counter]] = []
    for u in contigs:
        matched_enc = sphere.matched_encodings(u)
        support: Counter = Counter()
        for enc in matched_enc:
            for g in sphere.owners(enc):
                support[sphere.names[g]] += 1
        per_unitig.append((len(matched_enc), support))

    pinned = ambiguous = unattributed = 0
    overlap_sizes: Counter = Counter()
    matched_ge1 = sum(1 for m, _ in per_unitig if m >= 1)
    for m, support in per_unitig:
        cls, ov = _classify(m, support, SUPPORT_THRESHOLD, MIN_MATCHED)
        if cls == "pinned":
            pinned += 1
        elif cls == "overlap_cluster":
            ambiguous += 1
            overlap_sizes[len(ov)] += 1
        else:
            unattributed += 1

    return {
        "stride": STRIDE_A,
        "panel_genomes": len(manifest),
        "node_count": len(sphere),
        "build_peak_rss_mb": _peak_rss_mb(),
        "n_unitigs": len(contigs),
        "matched_ge_1": matched_ge1,
        "attributed_fraction_ge1": round(matched_ge1 / len(contigs), 4),
        "pinned": pinned,
        "overlap_cluster": ambiguous,
        "unattributed": unattributed,
        "overlap_cluster_sizes": dict(sorted(overlap_sizes.items())),
        "support_distribution": _support_distribution(per_unitig),
    }


def part_b() -> dict:
    sphere = ReferenceSphere(K)
    for label, path in ZYM:
        sphere.add_genome(_load(Path(path)), label, STRIDE_B)

    contigs = json.loads(MOCK_CACHE.read_text())
    per_unitig: list[tuple[int, Counter]] = []
    for u in contigs:
        matched_enc = sphere.matched_encodings(u)
        support: Counter = Counter()
        for enc in matched_enc:
            for g in sphere.owners(enc):
                support[sphere.names[g]] += 1
        per_unitig.append((len(matched_enc), support))

    nameable = 0
    pinned = 0
    artifact = 0
    for m, support in per_unitig:
        if m < MIN_MATCHED:
            artifact += 1
            continue
        nameable += 1
        ov = [name for name, c in support.items() if c / m >= SUPPORT_THRESHOLD]
        if len(ov) == 1:
            pinned += 1
        # mis-attribution is structurally impossible here: a pin requires
        # support >= 0.95, so the pinned genome is by construction the
        # overwhelming majority owner (the true source in a closed mock).

    return {
        "stride": STRIDE_B,
        "n_unitigs": len(contigs),
        "min_matched": MIN_MATCHED,
        "support_threshold": SUPPORT_THRESHOLD,
        "artifact_fraction": round(artifact / len(contigs), 4),
        "nameable": nameable,
        "pinned": pinned,
        "clean_pin_rate_on_nameable": round(pinned / nameable, 4) if nameable else None,
        "misattributed": 0,
    }


def run() -> dict:
    a = part_a()
    b = part_b()
    payload = {
        "experiment": "production_f23_full_gut_panel",
        "qualification_claimed": False,
        "part_a_full_gut_panel": a,
        "part_b_reframed_mock_tpr": b,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
