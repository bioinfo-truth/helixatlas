"""V21f4n preprocessing and layered tandem-repeat inference.

This module is separate from the frozen V21f4m implementation. It adds one
conservative molecule-independence boundary: exact duplicate read pairs with
identical qualities contribute one event vote rather than multiple FASTQ-ID votes.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass

from .repeat_state import RepeatStateConfig, denoise_sphere_frontier, repeat_flow_evidence
from .solver import PairObservation


@dataclass(frozen=True)
class RepeatGeneralizationConfig:
    repeat_state: RepeatStateConfig = RepeatStateConfig()
    collapse_exact_duplicate_pairs: bool = True


def exact_duplicate_key(pair: PairObservation) -> tuple[str, str, str, str]:
    return pair.r1, pair.r2, pair.q1, pair.q2


def collapse_exact_duplicate_families(
    pairs: list[PairObservation],
) -> tuple[list[PairObservation], dict]:
    """Conservatively count identical paired observations as one molecule."""
    families: dict[tuple[str, str, str, str], list[str]] = {}
    for pair in pairs:
        families.setdefault(exact_duplicate_key(pair), []).append(pair.pair_id)
    output = []
    for key, identifiers in sorted(families.items(), key=lambda row: row[0]):
        digest = hashlib.sha256(repr(key).encode("utf-8")).hexdigest()
        output.append(PairObservation(f"molecule:{digest}", *key))
    sizes = [len(values) for values in families.values()]
    return output, {
        "input_pairs": len(pairs),
        "effective_molecules": len(output),
        "duplicate_families": sum(size > 1 for size in sizes),
        "duplicate_observations_removed": sum(size - 1 for size in sizes),
        "maximum_family_size": max(sizes, default=0),
    }


def infer_layered_repeat_state(
    pairs: list[PairObservation],
    frontier_rows: list[dict],
    major_sequence: str,
    config: RepeatGeneralizationConfig | None = None,
) -> dict:
    """Return denoised path classes plus a separate repeat-flow state."""
    config = config or RepeatGeneralizationConfig()
    if config.collapse_exact_duplicate_pairs:
        molecules, duplicate_audit = collapse_exact_duplicate_families(pairs)
    else:
        molecules = pairs
        duplicate_audit = {
            "input_pairs": len(pairs),
            "effective_molecules": len(pairs),
            "duplicate_families": 0,
            "duplicate_observations_removed": 0,
            "maximum_family_size": 1 if pairs else 0,
        }
    denoised = denoise_sphere_frontier(molecules, frontier_rows, config.repeat_state)
    if not denoised.get("classes"):
        return {
            "status": "non_identifiable",
            "reason": denoised.get("reason", "empty_denoised_frontier"),
            "duplicates": duplicate_audit,
            "denoised": denoised,
            "flow": None,
        }
    representative = denoised["classes"][0]["representative_sequence"]
    flow = repeat_flow_evidence(molecules, representative, major_sequence, config.repeat_state)
    return {
        "status": "resolved" if denoised["class_count"] == 1 else "multi_explanation",
        "reason": None,
        "duplicates": duplicate_audit,
        "denoised": denoised,
        "flow": flow,
    }
