"""Production F29 — more reads (1M) to recover low-abundance species (revealed dev).

Re-runs the F27/F28 end-to-end on 1M reads (vs 500k) to recover more low-abundance
species, then reports three-tier attribution + genome-size-normalized abundance
and compares against the F27 baseline (4097 unitigs / 68 exact species).

Prereg: docs/production-f29-gate-spec.md (frozen before this run).
"""
from __future__ import annotations

import json
import resource
import time
from collections import Counter
from pathlib import Path

from helixatlas_path.int_debruijn import dedup_unitigs, int_unitigs
from helixatlas_path.naming import classify_tiers

from kmer_sphere_production_f27_real_end_to_end import (
    MANIFEST,
    META_R1,
    _labels,
    _load,
    _reservoir,
)
from kmer_sphere_production_f28_normalized_abundance import _name, _parse_genus

RESULT = Path("results/kmer_sphere_production_f29_more_reads.json")
UNITIG_CACHE = Path("data/meta_unitigs_1m_cache.json")
ATTRIBUTION_CACHE = Path("data/meta_attribution_1m_cache.json")

K_ASSEMBLY = 25
SEED = 7
READS = 1_000_000


def _peak_rss_mb() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(kb / (1024 * 1024) if kb > 10_000_000 else kb / 1024, 1)


def _assemble() -> tuple[list[str], float | None]:
    if UNITIG_CACHE.exists():
        return json.loads(UNITIG_CACHE.read_text()), None
    reads = _reservoir(META_R1, READS)
    t0 = time.time()
    contigs = dedup_unitigs(int_unitigs(reads, k=K_ASSEMBLY, min_support=2, min_len=500))
    dt = time.time() - t0
    UNITIG_CACHE.write_text(json.dumps(contigs))
    return contigs, dt


def run() -> dict:
    contigs, assemble_s = _assemble()
    t0 = time.time()
    _contigs, attrib = _name(unitig_cache=UNITIG_CACHE)
    name_s = time.time() - t0

    manifest = json.loads(MANIFEST.read_text())
    labels = _labels(manifest)
    label_to_len = {label: rec["length_bp"] for label, rec in zip(labels, manifest)}
    label_to_genus = {label: _parse_genus(rec["lineage"]) for label, rec in zip(labels, manifest)}

    ATTRIBUTION_CACHE.write_text(json.dumps(
        [{"len": l, "tier": t, "cands": c} for l, t, c in attrib]
    ))

    exact_bases: Counter = Counter()
    exact_unitigs: Counter = Counter()
    near_genus_bases: Counter = Counter()
    tier_counts: Counter = Counter()
    exact_species: set = set()

    for length, tier, cands in attrib:
        tier_counts[tier] += 1
        if tier == "exact" and len(cands) == 1:
            exact_bases[cands[0]] += length
            exact_unitigs[cands[0]] += 1
            exact_species.add(cands[0])
        elif tier == "near":
            if cands:
                near_genus_bases[label_to_genus[cands[0]]] += length

    exact_abundance = sorted(
        (
            {"species": sp, "unitigs": exact_unitigs[sp], "bases": b,
             "genome_size": label_to_len.get(sp, 1), "normalized": round(b / label_to_len.get(sp, 1), 6)}
            for sp, b in exact_bases.items()
        ),
        key=lambda r: -r["normalized"],
    )

    return {
        "experiment": "production_f29_more_reads",
        "qualification_claimed": False,
        "reads_sampled": READS,
        "n_unitigs_ge_500": len(contigs),
        "assemble_seconds": round(assemble_s, 1) if assemble_s else None,
        "name_seconds": round(name_s, 1),
        "peak_rss_mb": _peak_rss_mb(),
        "tier_counts": dict(tier_counts),
        "distinct_exact_species": len(exact_species),
        "exact_abundance_top20": exact_abundance[:20],
        "near_genus_bases_top10": [
            {"genus": g, "bases": b} for g, b in near_genus_bases.most_common(10)
        ],
        "baseline_f27": {"n_unitigs": 4097, "exact_species": 68},
    }


def main() -> None:
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
