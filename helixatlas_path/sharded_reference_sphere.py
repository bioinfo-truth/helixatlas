"""Sharded exact k-mer naming index — ReferenceSphere, partitioned for memory.

A single :class:`ReferenceSphere` grows as ``O(total distinct k-mers)``.  Naming
340-bp unitigs against thousands of reference genomes does not fit in RAM as one
index (F23: 300 genomes @ stride 13 = 65.7M nodes = 7.4GB).  A bottom-s MinHash
sketch is the *wrong* tool here: a 340-bp fragment shares ~L*(s/G) hashes with a
4096-sketch of a 3.2-Mbp genome (≈0.4 for L=321), so per-fragment coverage is
noise.  The exact inverted index is the only structure that preserves
short-fragment support, so we **shard** it: partition the panel across several
:class:`ReferenceSphere` instances, query each, and merge with union semantics.

Memory stays bounded at one shard; the panel can be arbitrarily large.  Support
is identical to a single-sphere ``annotate``: for every *position* (occurrence)
of the contig whose k-mer is present in >=1 shard, ``matched`` increments once
and every owner across all shards gets +1 support.  Cross-shard shared k-mers
(conserved 16S/tRNA) therefore credit both owners without double-counting the
occurrence.
"""
from __future__ import annotations

from collections import Counter

from .occurrence_index import reverse_complement
from .reference_sphere import ReferenceSphere, _encode_or_none

KMER = 20


class ShardedReferenceSphere:
    def __init__(self, k: int = KMER):
        self.k = k
        self.shards: list[ReferenceSphere] = []
        self.names: list[str] = []
        self._offset: list[int] = [0]  # global genome index of each shard's genome 0

    @property
    def n_genomes(self) -> int:
        return len(self.names)

    def __len__(self) -> int:
        return sum(len(s) for s in self.shards)

    def add_shard(self, genomes: list[tuple[str, str]], stride: int) -> None:
        """Index ``genomes`` (list of ``(name, sequence)``) as a new shard."""
        sphere = ReferenceSphere(self.k)
        for name, seq in genomes:
            sphere.add_genome(seq, name, stride)
        self.shards.append(sphere)
        self._offset.append(self._offset[-1] + len(sphere.names))
        self.names.extend(sphere.names)

    def _encodings(self, seq: str) -> list[int]:
        """Valid k-mer encodings of ``seq`` in position order (repeats kept)."""
        k = self.k
        out: list[int] = []
        for i in range(len(seq) - k + 1):
            enc = _encode_or_none(seq[i : i + k])
            if enc is not None:
                out.append(enc)
        return out

    def support_profile(self, contig: str) -> tuple[int, dict[str, float]]:
        """Threshold-free support profile of ``contig`` across all shards.

        Returns ``(matched, profile)`` with union semantics: ``matched`` counts
        each contig position whose k-mer is in >=1 shard once (cross-shard shared
        k-mers credit both owners but do not double-count the occurrence);
        ``profile`` maps each global genome name to its support fraction.
        """
        fwd = self._encodings(contig)
        rc = self._encodings(reverse_complement(contig))

        def _hits(encs: list[int]) -> int:
            total = 0
            for sphere in self.shards:
                owners = sphere._owners
                for enc in encs:
                    if enc in owners:
                        total += 1
            return total

        encs = fwd if _hits(fwd) >= _hits(rc) else rc

        matched = 0
        support: Counter = Counter()
        for enc in encs:
            found = False
            for si, sphere in enumerate(self.shards):
                lst = sphere._owners.get(enc)
                if lst is None:
                    continue
                found = True
                base = self._offset[si]
                for gi in lst:
                    support[base + gi] += 1
            if found:
                matched += 1

        if matched == 0:
            return 0, {}
        return matched, {self.names[g]: c / matched for g, c in support.items()}

    def annotate(
        self, contig: str, support_threshold: float = 0.95, min_matched: int = 10
    ) -> tuple[int, Counter, list[str]]:
        """Overlap-aware annotation across all shards.

        Returns ``(matched, support, overlap)`` where ``matched`` is the number
        of contig positions (occurrences) whose k-mer is in >=1 shard, ``support``
        maps each global genome index to its occurrence count, and ``overlap`` is
        the list of global genome indices with support >= threshold (sorted by
        descending support) — matching :meth:`ReferenceSphere.annotate`.
        """
        fwd = self._encodings(contig)
        rc = self._encodings(reverse_complement(contig))

        def _hits(encs: list[int]) -> int:
            total = 0
            for sphere in self.shards:
                owners = sphere._owners
                for enc in encs:
                    if enc in owners:
                        total += 1
            return total

        encs = fwd if _hits(fwd) >= _hits(rc) else rc

        matched = 0
        support: Counter = Counter()
        for enc in encs:  # iterate positions (occurrences); count each once
            found = False
            for si, sphere in enumerate(self.shards):
                lst = sphere._owners.get(enc)
                if lst is None:
                    continue
                found = True
                base = self._offset[si]
                for gi in lst:
                    support[base + gi] += 1
            if found:
                matched += 1

        if matched < min_matched:
            return matched, support, []

        ov = [g for g, c in support.items() if c / matched >= support_threshold]
        ov.sort(key=lambda g: -support[g])
        return matched, support, ov
