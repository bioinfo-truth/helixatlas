"""Production F27 — real-metagenome end-to-end attribution (revealed dev).

F14's real end-to-end stalled on depth (30k reads) and panel (84% unattributed).
F24 fixed the panel (3331 UHGG v2 species reps); F26/naming fixed the threshold
(three-tier, threshold-free profile).  F27 runs the full F3 acceptance on the
real unknown-composition sample ERR16080110:

reads (500k) -> int_unitigs assembly -> sharded 3331-panel naming
(support_profile + classify_tiers) -> exact / near / unknown attribution + abundance.

Prereg: docs/production-f27-gate-spec.md (frozen before this run).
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
from helixatlas_path.naming import classify_tiers
from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.reference_sphere import ReferenceSphere, _encode_or_none

RESULT = Path("results/kmer_sphere_production_f27_real_end_to_end.json")
META_R1 = Path("data/ncbi/production_f3_metagenome/meta_R1.fastq.gz")
MANIFEST = Path("data/ncbi/production_f24_gut/manifest.json")
UNITIG_CACHE = Path("data/meta_unitigs_cache.json")

K_ASSEMBLY = 25
K_REF = 20
STRIDE = 13
SHARD_SIZE = 300
SEED = 7
MOCK_READS = 500_000
MIN_MATCHED = 10
EXACT = 0.95
NEAR = 0.50
TOP_K = 5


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


def _encs(seq: str, k: int = K_REF) -> list[int]:
    out: list[int] = []
    for i in range(len(seq) - k + 1):
        enc = _encode_or_none(seq[i : i + k])
        if enc is not None:
            out.append(enc)
    return out


def _peak_rss_mb() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(kb / (1024 * 1024) if kb > 10_000_000 else kb / 1024, 1)


def _chunks(manifest: list[dict], size: int) -> list[list[dict]]:
    return [manifest[i : i + size] for i in range(0, len(manifest), size)]


def _assemble() -> tuple[list[str], float | None]:
    if UNITIG_CACHE.exists():
        return json.loads(UNITIG_CACHE.read_text()), None
    reads = _reservoir(META_R1, MOCK_READS)
    t0 = time.time()
    contigs = dedup_unitigs(int_unitigs(reads, k=K_ASSEMBLY, min_support=2, min_len=500))
    dt = time.time() - t0
    UNITIG_CACHE.write_text(json.dumps(contigs))
    return contigs, dt


def run() -> dict:
    contigs, assemble_s = _assemble()
    manifest = json.loads(MANIFEST.read_text())
    labels = _labels(manifest)
    n = len(contigs)

    fwd = [_encs(u) for u in contigs]
    rc = [_encs(reverse_complement(u)) for u in contigs]
    fwd_flag = [[False] * len(e) for e in fwd]
    rc_flag = [[False] * len(e) for e in rc]
    fwd_sup: list[Counter] = [Counter() for _ in range(n)]
    rc_sup: list[Counter] = [Counter() for _ in range(n)]

    shards = _chunks(manifest, SHARD_SIZE)
    base = 0
    t0 = time.time()
    for si, chunk in enumerate(shards, 1):
        sphere = ReferenceSphere(K_REF)
        for rec, label in zip(chunk, labels[base : base + len(chunk)]):
            sphere.add_genome(_load(Path(rec["file"])), label, STRIDE)
        for i in range(n):
            owners = sphere._owners
            for j, enc in enumerate(fwd[i]):
                lst = owners.get(enc)
                if lst is not None:
                    fwd_flag[i][j] = True
                    for gi in lst:
                        fwd_sup[i][base + gi] += 1
            for j, enc in enumerate(rc[i]):
                lst = owners.get(enc)
                if lst is not None:
                    rc_flag[i][j] = True
                    for gi in lst:
                        rc_sup[i][base + gi] += 1
        base += len(chunk)
        print(f"shard {si}/{len(shards)} done ({time.time()-t0:.0f}s)", flush=True)

    # classify each unitig
    tier_counts: Counter = Counter()
    abundance: Counter = Counter()
    nameable = 0
    attributed = 0
    sample = {"exact": [], "near": [], "unknown": []}
    for i in range(n):
        fwd_m = sum(fwd_flag[i])
        rc_m = sum(rc_flag[i])
        if fwd_m >= rc_m:
            matched, sup = fwd_m, fwd_sup[i]
        else:
            matched, sup = rc_m, rc_sup[i]
        profile = {labels[g]: c / matched for g, c in sup.items()} if matched else {}
        tier, cands = classify_tiers(matched, profile, min_matched=MIN_MATCHED, exact=EXACT, near=NEAR, top_k=TOP_K)
        tier_counts[tier] += 1
        if matched >= MIN_MATCHED:
            nameable += 1
            if tier != "unknown":
                attributed += 1
                for g in cands:
                    abundance[g] += 1
        # small sample for transparency
        if len(sample[tier]) < 3:
            sample[tier].append({"len": len(contigs[i]), "matched": matched, "cands": cands})

    return {
        "experiment": "production_f27_real_end_to_end",
        "qualification_claimed": False,
        "reads_sampled": MOCK_READS,
        "n_unitigs_ge_500": n,
        "assemble_seconds": round(assemble_s, 1) if assemble_s else None,
        "name_seconds": round(time.time() - t0, 1),
        "peak_rss_mb": _peak_rss_mb(),
        "panel_genomes": len(manifest),
        "tier_counts": dict(tier_counts),
        "nameable": nameable,
        "attributed": attributed,
        "attributed_fraction_of_nameable": round(attributed / nameable, 4) if nameable else None,
        "top_abundance": [
            {"species": s, "unitigs": c} for s, c in abundance.most_common(20)
        ],
        "sample": sample,
    }


def main() -> None:
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
