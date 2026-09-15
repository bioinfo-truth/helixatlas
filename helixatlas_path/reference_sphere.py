"""Multiplicity-aware reference sphere — k-mer -> owning-genome tuple.

The F3/F4 annotation used a lossy "last-wins" index (``k-mer -> one genome``);
a k-mer shared across genomes was silently overwritten by whichever genome was
added last, so a single organism's reads got fragmented across several strains.
This module replaces it with a **multi-owner** index that preserves overlap:
every k-mer maps to the full tuple of genomes that contain it.  A shared k-mer
is then an explicit ``belongs-to {i, j, ...}`` fact, not an arbitrary singleton,
so annotation is alignment-free AND overlap-aware.

Two things live here:

- ``encode_kmer`` / ``decode_kmer`` — the 2-bit ACGT packing.  This consolidates
  the private ``_encode`` copies that had accumulated in the F3/F4 runners and
  ``strain_calibration``; the packing itself is unchanged.
- ``ReferenceSphere`` — the multi-owner index.  Sampling is **value-based**
  (``encode(kmer) % stride == 0``) rather than per-genome position-based, so a
  k-mer shared by several genomes is included for *all* of its owners or none
  of them.  The recorded multiplicity is therefore the true multiplicity of the
  sampled subset — never an artifact of each genome sampling a different
  position.
"""

from __future__ import annotations

from collections import Counter

from .occurrence_index import reverse_complement

KMER = 20
_BASES_ENCODE = {"A": 0, "C": 1, "G": 2, "T": 3}
_BASES_DECODE = "ACGT"


def encode_kmer(kmer: str) -> int:
    """2-bit-pack an ACGT k-mer into an int (raises KeyError on ambiguous bases)."""
    v = 0
    for b in kmer:
        v = (v << 2) | _BASES_ENCODE[b]
    return v


def decode_kmer(encoded: int, k: int = KMER) -> str:
    """Inverse of :func:`encode_kmer` (least-significant base is the 3' end)."""
    out = []
    for _ in range(k):
        out.append(_BASES_DECODE[encoded & 3])
        encoded >>= 2
    return "".join(reversed(out))


def _encode_or_none(kmer: str) -> int | None:
    """Tolerant encode: return None for any non-ACGT base (e.g. 'N')."""
    v = 0
    for b in kmer:
        c = _BASES_ENCODE.get(b)
        if c is None:
            return None
        v = (v << 2) | c
    return v


class ReferenceSphere:
    """Multi-owner k-mer index: ``encoded k-mer -> tuple[int, ...]`` of owners.

    ``add_genome`` records every k-mer whose encoded value satisfies
    ``enc % stride == 0``.  Because the predicate depends only on the k-mer
    value, a shared k-mer is admitted for every genome that contains it.
    """

    def __init__(self, k: int = KMER):
        self.k = k
        self.names: list[str] = []
        self._owners: dict[int, list[int]] = {}

    @property
    def n_genomes(self) -> int:
        return len(self.names)

    def __len__(self) -> int:
        return len(self._owners)

    def __contains__(self, enc: int) -> bool:
        return enc in self._owners

    def add_genome(self, genome: str, name: str, stride: int) -> int:
        """Index ``genome``; return its genome index.  Value-based sampling.

        Uses a rolling 2-bit encode (one shift/mask per base) so a whole genome
        is indexed in O(length) without materializing every k-mer string.
        """
        gi = len(self.names)
        self.names.append(name)
        k = self.k
        owners = self._owners
        mask = (1 << (2 * k)) - 1
        enc = 0
        valid = 0  # consecutive valid (ACGT) bases in the current window
        for b in genome:
            c = _BASES_ENCODE.get(b)
            if c is None:  # ambiguous base (N): reset the window
                enc = 0
                valid = 0
                continue
            enc = ((enc << 2) | c) & mask
            valid = min(valid + 1, k)
            if valid == k and enc % stride == 0:
                lst = owners.get(enc)
                if lst is None:
                    owners[enc] = [gi]
                elif lst[-1] != gi:  # dedupe repeats within one genome
                    lst.append(gi)
        return gi

    def owners(self, enc: int) -> tuple[int, ...]:
        """All genomes containing ``enc`` (empty if absent)."""
        return tuple(self._owners.get(enc, ()))

    def multiplicity(self, enc: int) -> int:
        """Number of genomes containing ``enc`` (0 if absent)."""
        return len(self._owners.get(enc, ()))

    def multiplicity_distribution(self) -> Counter:
        """Count of k-mers by multiplicity: {m: #k-mers owned by exactly m genomes}."""
        return Counter(len(v) for v in self._owners.values())

    def genome_kmer_sizes(self) -> list[int]:
        """Per-genome count of indexed k-mers (|S_g|, including shared)."""
        sizes = [0] * len(self.names)
        for owners in self._owners.values():
            for g in owners:
                sizes[g] += 1
        return sizes

    def pairwise_intersections(self) -> Counter:
        """|S_i ∩ S_j| for every unordered pair, keyed by ``(min, max)``."""
        inter: Counter = Counter()
        for owners in self._owners.values():
            for a in range(len(owners)):
                for b in range(a + 1, len(owners)):
                    if owners[a] != owners[b]:
                        inter[(owners[a], owners[b])] += 1
        return inter

    def pairwise_jaccards(self) -> list[list[float]]:
        """|S_i ∩ S_j| / |S_i ∪ S_j| for every genome pair (Jaccard of k-mer sets)."""
        sizes = self.genome_kmer_sizes()
        inter = self.pairwise_intersections()
        n = len(self.names)
        mat = [[0.0] * n for _ in range(n)]
        for i in range(n):
            mat[i][i] = 1.0
        for (a, b), cnt in inter.items():
            union = sizes[a] + sizes[b] - cnt
            j = cnt / union if union else 0.0
            mat[a][b] = mat[b][a] = j
        return mat

    def matched_encodings(self, seq: str) -> list[int]:
        """Encoded k-mers of ``seq`` present here, on its *better* orientation.

        Reads are double-stranded and the sphere is single-stranded (forward
        literal only), so a read is matched in the orientation that yields more
        hits — ``max(matches(forward), matches(reverse_complement))`` — exactly
        as ``strain_calibration.measure_epsilon_base`` does.  Unioning both
        orientations would let a forward read's reverse complement spuriously
        cross-match another genome (an inversion/RC repeat), diluting the true
        owner's support; one read is one observation, so only one orientation
        contributes k-mers.
        """
        k = self.k

        def _orient(s: str) -> list[int]:
            out: list[int] = []
            for i in range(len(s) - k + 1):
                enc = _encode_or_none(s[i : i + k])
                if enc is not None and enc in self._owners:
                    out.append(enc)
            return out

        fwd = _orient(seq)
        rc = _orient(reverse_complement(seq))
        return fwd if len(fwd) >= len(rc) else rc

    def support_profile(self, contig: str) -> tuple[int, dict[str, float]]:
        """Threshold-free support profile of ``contig``.

        Returns ``(matched, profile)`` where ``matched`` is the number of contig
        positions (occurrences) whose k-mer is present in this sphere (better
        orientation, as :meth:`matched_encodings`), and ``profile`` maps each
        owning genome *name* to its support fraction (occurrences owned /
        matched).  No threshold is applied — callers decide
        (``helixatlas_path.naming.classify_tiers``).
        """
        encodings = self.matched_encodings(contig)
        if not encodings:
            return 0, {}
        support: Counter = Counter()
        owners = self._owners
        for enc in encodings:
            for g in owners[enc]:
                support[g] += 1
        n = len(encodings)
        return n, {self.names[g]: c / n for g, c in support.items()}

    def annotate(
        self, encodings: list[int], support_threshold: float = 0.95
    ) -> tuple[int, ...]:
        """Overlap-aware annotation of one read's matched k-mers.

        ``support(g)`` = fraction of matched k-mers whose owner set contains
        ``g``.  Keep genomes with support ≥ ``support_threshold`` (a single
        principled threshold, not a hand-set N), ordered by support then index.
        Returns ``()`` when no k-mer matched.

        A singleton pins the read to one genome (high confidence); a set of >1
        is an explicit overlap cluster (honest ambiguity, never a wrong
        singleton — the true owner always has support ≈ 1.0).
        """
        if not encodings:
            return ()
        matched = 0
        support: Counter = Counter()
        for enc in encodings:
            owners = self._owners.get(enc)
            if owners is None:
                continue
            matched += 1
            for g in owners:
                support[g] += 1
        if matched == 0:
            return ()
        keep = [g for g, c in support.items() if c / matched >= support_threshold]
        keep.sort(key=lambda g: (-support[g], g))
        return tuple(keep)

    def to_last_wins(self) -> dict[int, int]:
        """Lossy F3/F4-style index: each k-mer -> its *last* owner (overwrite)."""
        return {enc: owners[-1] for enc, owners in self._owners.items()}
