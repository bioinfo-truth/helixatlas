"""Minimum-genome attribution of sphere-flow to genome count + copy number.

Parsimony picks the fewest genomes first.  The K=1 hypothesis explains every
segment's flow ratio ``R`` as one genome whose integer copy number equals the
segment's local multiplicity ``m``.  A segment that *commits* to a different
integer (``m_hat != m``) is a coherent residual that K=1 cannot explain and
therefore requires K>=2.  An *abstained* segment is insufficient evidence, not
a residual — it does not force a second genome.
"""

from __future__ import annotations

from .sphere_flow import SegmentInference


def minimum_genome_attribution(segment_inferences: list[SegmentInference]) -> dict:
    """Return ``{K, explained, coherent_residual, abstained}``.

    ``K`` is 1 when no segment commits to a wrong copy number, else 2 (the
    minimum number of genomes implied by a coherent residual).
    """
    coherent_residual = [
        seg
        for seg in segment_inferences
        if seg.committed and seg.m_hat != seg.local_multiplicity
    ]
    abstained = [seg for seg in segment_inferences if not seg.committed]
    return {
        "K": 1 if not coherent_residual else 2,
        "explained_segments": len(segment_inferences) - len(coherent_residual),
        "coherent_residual_segments": len(coherent_residual),
        "abstained_segments": len(abstained),
    }


def attribut_by_flank_consistency(junction_sequences: list[str]) -> int:
    """Attribute genome count from copy downstream-junction consistency.

    ``junction_sequences[i]`` is the junction-spanning literal (repeat suffix +
    downstream flank prefix) of copy ``i``.  Identical junction literals mean the
    copies are indistinguishable -> one genome with internal copy number
    (K=1).  Distinct junction literals mean copy-specific flanks -> two genomes
    (K=2).  This is the flank discriminator that flow alone cannot provide.
    """
    return 1 if len(set(junction_sequences)) == 1 else 2
