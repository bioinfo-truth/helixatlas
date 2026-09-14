"""Production F24 — full gut panel (all 3331 UHGG v2 species reps), sharded index.

The 3331-genome exact k-mer index does not fit in RAM as one ReferenceSphere
(300 @ stride13 = 7.4GB).  F24 shards the panel (~300 genomes/shard), builds one
shard at a time, accumulates per-unitig support across shards with union
semantics, and frees each shard — memory stays bounded at one shard while the
panel covers the full qualified UHGG v2 set.

Prereg: docs/production-f24-gate-spec.md (frozen before this run).
"""
from __future__ import annotations

import gzip
import json
import resource
import time
from collections import Counter
from pathlib import Path

from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.reference_sphere import ReferenceSphere, _encode_or_none

RESULT = Path("results/kmer_sphere_production_f24_full_panel_sharded.json")
GUT_CACHE = Path("data/ncbi/production_f18_gut/unitigs_cache.json")
MANIFEST = Path("data/ncbi/production_f24_gut/manifest.json")

K = 20
STRIDE = 13
SHARD_SIZE = 300
SUPPORT_THRESHOLD = 0.95
MIN_MATCHED = 10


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


def _encs(seq: str, k: int = K) -> list[int]:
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


def _classify(matched: int, support: Counter, names: list[str]) -> tuple[str, list[str]]:
    if matched < MIN_MATCHED:
        return "unattributed", []
    ov = [g for g, c in support.items() if c / matched >= SUPPORT_THRESHOLD]
    ov.sort(key=lambda g: -support[g])
    if not ov:
        return "unattributed", []
    if len(ov) == 1:
        return "pinned", [names[ov[0]]]
    return "overlap_cluster", [names[g] for g in ov]


def run(
    manifest_path: Path = MANIFEST,
    contigs_path: Path = GUT_CACHE,
    shard_size: int = SHARD_SIZE,
) -> dict:
    manifest = json.loads(manifest_path.read_text())
    labels = _labels(manifest)
    contigs = json.loads(contigs_path.read_text())
    n = len(contigs)

    fwd = [_encs(u) for u in contigs]
    rc = [_encs(reverse_complement(u)) for u in contigs]
    fwd_flag = [[False] * len(e) for e in fwd]
    rc_flag = [[False] * len(e) for e in rc]
    fwd_sup: list[Counter] = [Counter() for _ in range(n)]
    rc_sup: list[Counter] = [Counter() for _ in range(n)]

    shards = _chunks(manifest, shard_size)
    base = 0
    t0 = time.time()
    for si, chunk in enumerate(shards, 1):
        sphere = ReferenceSphere(K)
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
        print(f"shard {si}/{len(shards)} done ({len(sphere)} nodes, {time.time()-t0:.0f}s)", flush=True)

    pinned = overlap = unattributed = 0
    matched_ge1 = 0
    overlap_sizes: Counter = Counter()
    top_support_hist: Counter = Counter()
    for i in range(n):
        fwd_m = sum(fwd_flag[i])
        rc_m = sum(rc_flag[i])
        if fwd_m >= rc_m:
            matched, support = fwd_m, fwd_sup[i]
        else:
            matched, support = rc_m, rc_sup[i]
        if matched >= 1:
            matched_ge1 += 1
        if matched == 0:
            top_support_hist["no_match"] += 1
        else:
            top = max(support.values()) / matched if support else 0.0
            top_support_hist[f"{int(top * 10) / 10:.1f}"] += 1
        cls, ov = _classify(matched, support, labels)
        if cls == "pinned":
            pinned += 1
        elif cls == "overlap_cluster":
            overlap += 1
            overlap_sizes[len(ov)] += 1
        else:
            unattributed += 1

    return {
        "experiment": "production_f24_full_panel_sharded",
        "qualification_claimed": False,
        "stride": STRIDE,
        "panel_genomes": len(manifest),
        "n_shards": len(shards),
        "shard_size": shard_size,
        "build_query_seconds": round(time.time() - t0, 1),
        "peak_rss_mb": _peak_rss_mb(),
        "n_unitigs": n,
        "matched_ge_1": matched_ge1,
        "attributed_fraction_ge1": round(matched_ge1 / n, 4),
        "pinned": pinned,
        "overlap_cluster": overlap,
        "unattributed": unattributed,
        "overlap_cluster_sizes": dict(sorted(overlap_sizes.items())),
        "support_distribution": dict(sorted(top_support_hist.items())),
    }


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, default=MANIFEST)
    ap.add_argument("--contigs", type=Path, default=GUT_CACHE)
    ap.add_argument("--result", type=Path, default=RESULT)
    ap.add_argument("--shard-size", type=int, default=SHARD_SIZE)
    args = ap.parse_args()

    payload = run(args.manifest, args.contigs, args.shard_size)
    args.result.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
