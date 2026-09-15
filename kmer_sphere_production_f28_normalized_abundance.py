"""Production F28 — genome-size-normalized abundance (revealed dev).

F27 reported abundance as raw unitig counts, biased toward large genomes.  F28
re-runs the sharded 3331-panel naming on the cached 4097 unitigs (dumping the
per-unitig attribution), then reports genome-size-normalized abundance:

    coverage_proxy(species) = sum(unitig length attributed to species) / genome_size

exact-tier unitigs attribute to species; near-tier unitigs are reported at genus
level (honest — same-genus k-mer sharing cannot be split at species level);
unknown is reported as unattributed bases.

Prereg: docs/production-f28-gate-spec.md (frozen before this run).
"""
from __future__ import annotations

import json
import time
from collections import Counter
from pathlib import Path

from helixatlas_path.naming import classify_tiers
from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.reference_sphere import ReferenceSphere

from kmer_sphere_production_f27_real_end_to_end import (
    K_REF,
    MANIFEST,
    MIN_MATCHED,
    EXACT,
    NEAR,
    SHARD_SIZE,
    STRIDE,
    TOP_K,
    _chunks,
    _encs,
    _labels,
    _load,
)

RESULT = Path("results/kmer_sphere_production_f28_normalized_abundance.json")
UNITIG_CACHE = Path("data/meta_unitigs_cache.json")
ATTRIBUTION_CACHE = Path("data/meta_attribution_cache.json")


def _parse_genus(lineage: str) -> str:
    for field in lineage.split(";"):
        f = field.strip()
        if f.startswith("g__"):
            return f[3:]
    return "unknown_genus"


def _name(
    unitig_cache: Path = UNITIG_CACHE,
) -> tuple[list[str], list[tuple[int, str, list[str]]]]:
    """Re-run sharded naming; return (unitigs, [(len, tier, candidates)])."""
    contigs = json.loads(unitig_cache.read_text())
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

    attrib = []
    for i in range(n):
        fwd_m = sum(fwd_flag[i])
        rc_m = sum(rc_flag[i])
        if fwd_m >= rc_m:
            matched, sup = fwd_m, fwd_sup[i]
        else:
            matched, sup = rc_m, rc_sup[i]
        profile = {labels[g]: c / matched for g, c in sup.items()} if matched else {}
        tier, cands = classify_tiers(matched, profile, min_matched=MIN_MATCHED, exact=EXACT, near=NEAR, top_k=TOP_K)
        attrib.append((len(contigs[i]), tier, cands))
    return contigs, attrib


def run() -> dict:
    contigs, attrib = _name()
    manifest = json.loads(MANIFEST.read_text())
    labels = _labels(manifest)
    label_to_len = {label: rec["length_bp"] for label, rec in zip(labels, manifest)}
    label_to_genus = {label: _parse_genus(rec["lineage"]) for label, rec in zip(labels, manifest)}

    # dump attribution for reuse
    ATTRIBUTION_CACHE.write_text(json.dumps(
        [{"len": l, "tier": t, "cands": c} for l, t, c in attrib]
    ))

    exact_bases: Counter = Counter()
    exact_unitigs: Counter = Counter()
    near_genus_bases: Counter = Counter()
    near_bases = 0
    unknown_bases = 0
    tier_counts: Counter = Counter()

    for length, tier, cands in attrib:
        tier_counts[tier] += 1
        if tier == "exact" and len(cands) == 1:
            exact_bases[cands[0]] += length
            exact_unitigs[cands[0]] += 1
        elif tier == "near":
            near_bases += length
            if cands:
                # attribute near-tier length to the top candidate's genus (informational)
                near_genus_bases[label_to_genus[cands[0]]] += length
        else:
            unknown_bases += length

    exact_abundance = []
    for sp, bases in exact_bases.items():
        gsize = label_to_len.get(sp, 1)
        exact_abundance.append({
            "species": sp,
            "unitigs": exact_unitigs[sp],
            "bases": bases,
            "genome_size": gsize,
            "normalized": round(bases / gsize, 6),
        })
    exact_abundance.sort(key=lambda r: -r["normalized"])

    return {
        "experiment": "production_f28_normalized_abundance",
        "qualification_claimed": False,
        "n_unitigs": len(contigs),
        "tier_counts": dict(tier_counts),
        "total_bases": {
            "exact": sum(exact_bases.values()),
            "near": near_bases,
            "unknown": unknown_bases,
        },
        "exact_abundance_top20": exact_abundance[:20],
        "near_genus_bases_top10": [
            {"genus": g, "bases": b} for g, b in near_genus_bases.most_common(10)
        ],
    }


def main() -> None:
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
