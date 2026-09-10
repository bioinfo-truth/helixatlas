"""Reference-free strain resolution via connectivity (same-molecule co-occurrence).

Coverage (F4) and composition (F6) both stop at species level: they cannot tell
two near-identical strains apart because the strains share ~99% of their
sequence and differ only by scattered SNPs.  The missing signal is
*connectivity* — which variant allele co-occurs with which on the SAME read.
A single SNP cannot name a strain, but the co-occurrence of alleles across
adjacent SNPs chains into two haplotypes.

This module implements that reference-free:

1. ``detect_variant_sites`` — find variant sites from read k-mer *bifurcations*:
   a k-mer ``L`` followed by two distinct next k-mers (both well-supported) marks
   the base just after ``L`` as a variant position.
2. ``phase_haplotypes`` — walk each read; where it spans a variant site, record
   the allele; the 2x2 co-occurrence of adjacent sites decides their relative
   phase, and BFS chains the sites into two haplotypes.
3. ``estimate_abundance`` — sum per-haplotype allele support into an abundance
   ratio.

Only reads are consumed by the algorithm; references are used solely to
evaluate the result against a known truth (never inside these functions).
"""

from __future__ import annotations

from collections import Counter, defaultdict

KMER = 20


def detect_variant_sites(reads: list[str], k: int = KMER, min_support: int = 5) -> list:
    """Reference-free variant sites from read k-mer bifurcations.

    Returns a list of ``(left_kmer, allele_a, allele_b, support_a, support_b)``:
    ``left_kmer`` is the k-mer immediately upstream of the variant base, and the
    two alleles are the two distinct next k-mers observed with ``>= min_support``
    each.
    """
    next_map: dict[str, Counter] = defaultdict(Counter)
    for read in reads:
        for i in range(len(read) - k):
            left = read[i : i + k]
            nxt = read[i + 1 : i + 1 + k]
            next_map[left][nxt] += 1

    sites: list = []
    for left, cnt in next_map.items():
        if len(cnt) < 2:
            continue
        (a, ca), (b, cb) = cnt.most_common(2)
        if ca >= min_support and cb >= min_support:
            sites.append((left, a, b, ca, cb))
    return sites


def _read_walk(
    read: str,
    site_by_left: dict[str, int],
    allele_to_site_ai: dict[str, tuple[int, int]],
    k: int,
) -> list[tuple[int, int]]:
    """Ordered ``(site_id, allele_index)`` list for one read."""
    walk: list[tuple[int, int]] = []
    for i in range(len(read) - k):
        site = site_by_left.get(read[i : i + k])
        if site is None:
            continue
        hit = allele_to_site_ai.get(read[i + 1 : i + 1 + k])
        if hit is not None:
            walk.append(hit)
    return walk


def _build_index(sites: list) -> tuple[dict[str, int], dict[str, tuple[int, int]]]:
    site_by_left: dict[str, int] = {}
    allele_to_site_ai: dict[str, tuple[int, int]] = {}
    for j, (left, a, b, _ca, _cb) in enumerate(sites):
        site_by_left[left] = j
        allele_to_site_ai[a] = (j, 0)
        allele_to_site_ai[b] = (j, 1)
    return site_by_left, allele_to_site_ai


def _phase_from_walks(walks: list[list[tuple[int, int]]], n: int) -> list[int]:
    """Phase ``n`` sites from per-molecule variant walks (co-occurrence + BFS)."""
    cooc: dict[tuple[int, int], list[list[int]]] = defaultdict(lambda: [[0, 0], [0, 0]])
    for walk in walks:
        for (si, ai), (sj, aj) in zip(walk, walk[1:]):
            if si == sj:
                continue
            key = (si, sj) if si < sj else (sj, si)
            if si < sj:
                cooc[key][ai][aj] += 1
            else:
                cooc[key][aj][ai] += 1

    adj: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
    for (i, j), m in cooc.items():
        diag = m[0][0] + m[1][1]
        off = m[0][1] + m[1][0]
        rel = 1 if diag >= off else -1
        conf = abs(diag - off)
        adj[i].append((j, rel, conf))
        adj[j].append((i, rel, conf))

    flip: list[int | None] = [None] * n
    for start in range(n):
        if flip[start] is not None:
            continue
        flip[start] = 0
        stack = [start]
        while stack:
            i = stack.pop()
            for (j, rel, _conf) in adj[i]:
                if flip[j] is None:
                    flip[j] = flip[i] if rel == 1 else 1 - flip[i]
                    stack.append(j)
    return [f if f is not None else 0 for f in flip]


def phase_haplotypes(sites: list, reads: list[str], k: int = KMER) -> list[int]:
    """Phase ``sites`` into two haplotypes from single-end reads (short-edge).

    ``flip[j] = 0`` means site j's ``allele_a`` belongs to haplotype 0;
    ``flip[j] = 1`` means ``allele_a`` belongs to haplotype 1.  The global
    haplotype labelling is arbitrary (up to a single overall flip).  Only
    variants co-observed on ONE read are linked.
    """
    site_by_left, allele_to_site_ai = _build_index(sites)
    walks = [_read_walk(r, site_by_left, allele_to_site_ai, k) for r in reads]
    return _phase_from_walks(walks, len(sites))


def phase_haplotypes_fragments(
    sites: list, fragments: list[tuple[str, str]], k: int = KMER
) -> list[int]:
    """Phase ``sites`` from paired fragments (long-edge connectivity).

    ``fragments`` is a list of ``(r1, r2_forward)`` where ``r2_forward`` is the
    mate already reverse-complemented back to the template strand.  A fragment
    links any two variants across its ~insert length, so variants farther apart
    than a single read are still co-observed on one molecule and can be phased.
    """
    site_by_left, allele_to_site_ai = _build_index(sites)
    walks: list[list[tuple[int, int]]] = []
    for r1, r2 in fragments:
        w = _read_walk(r1, site_by_left, allele_to_site_ai, k)
        w += _read_walk(r2, site_by_left, allele_to_site_ai, k)
        walks.append(w)
    return _phase_from_walks(walks, len(sites))


def estimate_abundance(sites: list, flip: list[int]) -> float:
    """Abundance ratio haplotype-0 / haplotype-1 from per-haplotype allele support."""
    cov = [0.0, 0.0]
    for (_left, _a, _b, ca, cb), f in zip(sites, flip):
        cov[f] += ca
        cov[1 - f] += cb
    return cov[0] / cov[1] if cov[1] else float("inf")


def estimate_abundance_unphased(sites: list) -> float:
    """Abundance ratio from per-site major/minor allele counts — no phasing.

    At every variant site the two alleles' counts already carry the strain
    ratio; ranking each site into major/minor (the same strain is the major one
    at every site) and summing gives the ratio without ever linking sites.  This
    is the phasing-free (hence assembly-free) abundance baseline.

    Caveat: ranking noisy counts into major/minor is a selection on the noise,
    so this estimator is biased *upward* near a balanced ratio (r ≈ 1) — the
    max of two equal Poisson counts exceeds their mean.  It is reliable when one
    strain genuinely dominates (r ≳ 2).  For balanced mixtures, phase first or
    use a symmetric likelihood; this function is the cheap baseline, not a
    production estimator.
    """
    major = 0.0
    minor = 0.0
    for (_left, _a, _b, ca, cb) in sites:
        if ca >= cb:
            major += ca
            minor += cb
        else:
            major += cb
            minor += ca
    return major / minor if minor else float("inf")
