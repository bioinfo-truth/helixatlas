"""V5 fragment-phased candidate-path evidence and factorial evaluation.

This module has no simulator-truth dependency.  It receives opaque read names,
read strings, mate linkage, graph paths, and an allowed major/training model.
"""

from __future__ import annotations

import math
from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from itertools import product

import numpy as np

from branch_identifiability import MarkerSupportModel
from pilot import ReadRecord, reverse_complement
from unitig_bubble_validation import iter_kmers


MIN_PHASE_EVENTS = 2
MIN_PHASE_SPAN = 20
MIN_PHASE_FRAGMENTS = 4
MIN_SIDE_FRAGMENTS = 4
MAX_SIDE_FRACTION_DIFFERENCE = 0.08
MAX_MASS_RESIDUAL = 0.35
MIN_LOG10_LR = 6.0


@dataclass(frozen=True)
class PathConfig:
    phasing: bool
    path_localization: bool
    error_likelihood: bool
    band_conservation: bool

    @property
    def name(self) -> str:
        enabled = "".join(
            letter
            for letter, value in (
                ("P", self.phasing),
                ("G", self.path_localization),
                ("L", self.error_likelihood),
                ("B", self.band_conservation),
            )
            if value
        )
        return enabled or "baseline"

    @property
    def enabled_modules(self) -> int:
        return sum(
            (
                self.phasing,
                self.path_localization,
                self.error_likelihood,
                self.band_conservation,
            )
        )


PATH_CONFIGS = tuple(PathConfig(*values) for values in product((False, True), repeat=4))


def path_configuration_by_name(name: str) -> PathConfig:
    for config in PATH_CONFIGS:
        if config.name == name:
            return config
    raise KeyError(f"Unknown path configuration: {name}")


def canonical_word(word: str) -> str:
    return min(word, reverse_complement(word))


def global_alignment(left: str, right: str) -> tuple[str, str]:
    """Deterministic Needleman-Wunsch alignment for short graph paths."""
    n, m = len(left), len(right)
    score = np.empty((n + 1, m + 1), dtype=np.int32)
    trace = np.zeros((n + 1, m + 1), dtype=np.uint8)
    score[:, 0] = -2 * np.arange(n + 1)
    score[0, :] = -2 * np.arange(m + 1)
    trace[1:, 0] = 1
    trace[0, 1:] = 2
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            choices = (
                score[i - 1, j - 1] + (2 if left[i - 1] == right[j - 1] else -1),
                score[i - 1, j] - 2,
                score[i, j - 1] - 2,
            )
            best = max(choices)
            score[i, j] = best
            trace[i, j] = choices.index(best)
    aligned_left: list[str] = []
    aligned_right: list[str] = []
    i, j = n, m
    while i or j:
        direction = int(trace[i, j])
        if direction == 0:
            aligned_left.append(left[i - 1])
            aligned_right.append(right[j - 1])
            i -= 1
            j -= 1
        elif direction == 1:
            aligned_left.append(left[i - 1])
            aligned_right.append("-")
            i -= 1
        else:
            aligned_left.append("-")
            aligned_right.append(right[j - 1])
            j -= 1
    return "".join(reversed(aligned_left)), "".join(reversed(aligned_right))


def path_edit_events(dominant: str, alternate: str) -> list[dict]:
    """Return contiguous nonmatching alignment blocks in alternate coordinates."""
    aligned_dominant, aligned_alternate = global_alignment(dominant, alternate)
    events: list[dict] = []
    alternate_position = 0
    current: dict | None = None
    for dominant_base, alternate_base in zip(
        aligned_dominant, aligned_alternate, strict=True
    ):
        mismatch = dominant_base != alternate_base
        if mismatch and current is None:
            current = {
                "event_id": len(events),
                "alternate_start": alternate_position,
                "alternate_end": alternate_position,
                "dominant": "",
                "alternate": "",
            }
        if mismatch:
            assert current is not None
            if dominant_base != "-":
                current["dominant"] += dominant_base
            if alternate_base != "-":
                current["alternate"] += alternate_base
                current["alternate_end"] = alternate_position + 1
        elif current is not None:
            if current["alternate_end"] == current["alternate_start"]:
                current["alternate_end"] = current["alternate_start"] + 1
            events.append(current)
            current = None
        if alternate_base != "-":
            alternate_position += 1
    if current is not None:
        if current["alternate_end"] == current["alternate_start"]:
            current["alternate_end"] = current["alternate_start"] + 1
        events.append(current)
    return events


def marker_positions(sequence: str, markers: set[str]) -> dict[str, list[int]]:
    if not markers:
        return {}
    kmer = len(next(iter(markers)))
    positions: dict[str, list[int]] = defaultdict(list)
    for position, word in iter_kmers(sequence, kmer):
        canonical = canonical_word(word)
        if canonical in markers:
            positions[canonical].append(position)
    return dict(positions)


def event_marker_groups(candidate: dict) -> list[dict]:
    alternate = candidate["alternate_path"]
    markers = set(candidate["alternate_specific_markers"])
    positions = marker_positions(alternate, markers)
    kmer = len(next(iter(markers))) if markers else 21
    output = []
    for event in path_edit_events(candidate["dominant_path"], alternate):
        event_markers = sorted(
            marker
            for marker, starts in positions.items()
            if any(
                start < event["alternate_end"]
                and start + kmer > event["alternate_start"]
                for start in starts
            )
        )
        if not event_markers:
            continue
        output.append(event | {"markers": event_markers})
    for event_id, event in enumerate(output):
        event["event_id"] = event_id
    return output


def _scan_fragment_support(
    reads: list[ReadRecord],
    marker_sets: dict[str, set[str]],
    event_groups: list[dict],
) -> dict:
    all_markers = set().union(*marker_sets.values()) if marker_sets else set()
    marker_to_events: dict[str, set[int]] = defaultdict(set)
    for event in event_groups:
        for marker in event["markers"]:
            marker_to_events[marker].add(int(event["event_id"]))
    fragments: dict[str, set[str]] = {key: set() for key in marker_sets}
    event_fragments: dict[int, set[str]] = {
        int(event["event_id"]): set() for event in event_groups
    }
    fragment_events: dict[str, set[int]] = defaultdict(set)
    joint_mates: Counter[int] = Counter()
    joint_orientations: Counter[str] = Counter()
    if not all_markers:
        return {
            "fragments": fragments,
            "event_fragments": event_fragments,
            "fragment_events": fragment_events,
            "joint_mates": joint_mates,
            "joint_orientations": joint_orientations,
        }
    kmer = len(next(iter(all_markers)))
    for read in reads:
        fragment = read.name.rsplit("/", 1)[0]
        read_events: set[int] = set()
        read_orientations: set[str] = set()
        for _, word in iter_kmers(read.sequence, kmer):
            canonical = canonical_word(word)
            if canonical not in all_markers:
                continue
            for label, markers in marker_sets.items():
                if canonical in markers:
                    fragments[label].add(fragment)
            read_events.update(marker_to_events.get(canonical, set()))
            read_orientations.add(
                "canonical" if word == canonical else "reverse"
            )
        if read_events:
            fragment_events[fragment].update(read_events)
            for event_id in read_events:
                event_fragments[event_id].add(fragment)
            if len(read_events) >= 2:
                joint_mates[read.mate] += 1
                joint_orientations.update(read_orientations)
    return {
        "fragments": fragments,
        "event_fragments": event_fragments,
        "fragment_events": fragment_events,
        "joint_mates": joint_mates,
        "joint_orientations": joint_orientations,
    }


def _binomial_log_likelihood(successes: int, trials: int, probability: float) -> float:
    probability = min(max(probability, 1e-12), 1.0 - 1e-12)
    return successes * math.log(probability) + (trials - successes) * math.log1p(
        -probability
    )


def exact_context_count(context: str, sequences: tuple[str, ...] | list[str]) -> int:
    reverse = reverse_complement(context)
    total = 0
    for sequence in sequences:
        position = sequence.find(context)
        while position >= 0:
            total += 1
            position = sequence.find(context, position + 1)
        if reverse != context:
            position = sequence.find(reverse)
            while position >= 0:
                total += 1
                position = sequence.find(reverse, position + 1)
    return total


def exact_context_counts(
    contexts: list[str], sequences: tuple[str, ...] | list[str]
) -> list[int]:
    """Count many contexts and reverse complements in one genome pass."""
    transitions: list[dict[str, int]] = [{}]
    failure = [0]
    outputs: list[set[int]] = [set()]
    for context_id, context in enumerate(contexts):
        patterns = {context, reverse_complement(context)}
        for pattern in patterns:
            state = 0
            for base in pattern:
                next_state = transitions[state].get(base)
                if next_state is None:
                    next_state = len(transitions)
                    transitions[state][base] = next_state
                    transitions.append({})
                    failure.append(0)
                    outputs.append(set())
                state = next_state
            outputs[state].add(context_id)
    queue = deque(transitions[0].values())
    while queue:
        state = queue.popleft()
        for base, next_state in transitions[state].items():
            queue.append(next_state)
            fallback = failure[state]
            while fallback and base not in transitions[fallback]:
                fallback = failure[fallback]
            failure[next_state] = transitions[fallback].get(base, 0)
            outputs[next_state].update(outputs[failure[next_state]])
    counts = [0] * len(contexts)
    for sequence in sequences:
        state = 0
        for base in sequence:
            while state and base not in transitions[state]:
                state = failure[state]
            state = transitions[state].get(base, 0)
            for context_id in outputs[state]:
                counts[context_id] += 1
    return counts


def candidate_context(candidate: dict) -> str:
    left = candidate.get("left_flank_marker")
    right = candidate.get("right_flank_marker")
    return (
        (left[0] if left else "")
        + candidate["dominant_path"]
        + (right[-1] if right else "")
    )


def annotate_path_localization(
    candidate: dict,
    model: MarkerSupportModel,
    major_sequences: tuple[str, ...] | None,
) -> dict:
    context = candidate_context(candidate)
    if model.source == "external_pangenome":
        if major_sequences is None:
            raise ValueError("External path localization requires major sequences")
        count = exact_context_count(context, major_sequences)
        diagnostic = {
            "source": model.source,
            "context": context,
            "exact_context_count": count,
            "compatible": count == 1,
        }
    else:
        markers = {
            canonical_word(word)
            for _, word in iter_kmers(context, model.kmer)
        }
        supports = np.asarray([model.support(marker) for marker in markers], dtype=float)
        observed = supports[supports > 0]
        observed_fraction = len(observed) / max(1, len(supports))
        median = float(np.median(observed)) if len(observed) else 0.0
        p90 = float(np.quantile(observed, 0.9)) if len(observed) else math.inf
        mode = float(model.single_copy_mode)
        compatible = (
            observed_fraction >= 0.80
            and 0.5 * mode <= median <= 1.8 * mode
            and p90 <= 3.0 * mode
        )
        diagnostic = {
            "source": model.source,
            "context": context,
            "context_markers": len(markers),
            "observed_fraction": observed_fraction,
            "median_support": median,
            "p90_support": p90 if math.isfinite(p90) else None,
            "single_copy_mode": model.single_copy_mode,
            "compatible": compatible,
        }
    candidate["path_localization"] = diagnostic
    return candidate


def annotate_path_evidence(
    candidate: dict,
    reads: list[ReadRecord],
    error_rate: float,
) -> dict:
    events = event_marker_groups(candidate)
    alternate_markers = set(candidate["alternate_specific_markers"])
    dominant_markers = set(candidate["dominant_specific_markers"])
    alternate_positions = marker_positions(candidate["alternate_path"], alternate_markers)
    dominant_positions = marker_positions(candidate["dominant_path"], dominant_markers)
    alternate_midpoint = len(candidate["alternate_path"]) / 2
    dominant_midpoint = len(candidate["dominant_path"]) / 2

    def side(markers: set[str], positions: dict[str, list[int]], midpoint: float, left: bool):
        return {
            marker
            for marker in markers
            if positions.get(marker)
            and ((min(positions[marker]) < midpoint) if left else (max(positions[marker]) >= midpoint))
        }

    marker_sets = {
        "alternate": alternate_markers,
        "dominant": dominant_markers,
        "alternate_left": side(alternate_markers, alternate_positions, alternate_midpoint, True),
        "alternate_right": side(alternate_markers, alternate_positions, alternate_midpoint, False),
        "dominant_left": side(dominant_markers, dominant_positions, dominant_midpoint, True),
        "dominant_right": side(dominant_markers, dominant_positions, dominant_midpoint, False),
        "incoming_flank": {candidate["left_flank_marker"]} if candidate.get("left_flank_marker") else set(),
        "outgoing_flank": {candidate["right_flank_marker"]} if candidate.get("right_flank_marker") else set(),
    }
    scan = _scan_fragment_support(reads, marker_sets, events)
    fragment_events = scan["fragment_events"]
    event_centers = {
        int(event["event_id"]): (event["alternate_start"] + event["alternate_end"]) / 2
        for event in events
    }
    qualifying_joint = []
    for fragment, supported in fragment_events.items():
        positions = [event_centers[event_id] for event_id in supported]
        if len(positions) >= 2 and max(positions) - min(positions) >= MIN_PHASE_SPAN:
            qualifying_joint.append(fragment)

    groups = scan["fragments"]
    alternate = groups["alternate"]
    dominant = groups["dominant"]
    path_union = alternate | dominant
    q = len(alternate) / max(1, len(path_union))
    q = min(q, 1.0 - q)
    left_union = groups["alternate_left"] | groups["dominant_left"]
    right_union = groups["alternate_right"] | groups["dominant_right"]
    q_left = len(groups["alternate_left"]) / max(1, len(left_union))
    q_right = len(groups["alternate_right"]) / max(1, len(right_union))
    q_left = min(q_left, 1.0 - q_left)
    q_right = min(q_right, 1.0 - q_right)
    incoming = len(groups["incoming_flank"])
    outgoing = len(groups["outgoing_flank"])
    split = len(path_union)
    scale = max(1, incoming, outgoing, split)
    mass_residual = max(abs(incoming - split), abs(outgoing - split)) / scale
    masses = np.asarray([incoming, split, outgoing], dtype=float)
    band_cv = float(np.std(masses) / max(np.mean(masses), 1e-9))

    event_counts = [len(value) for value in fragment_events.values() if value]
    effective_events = max(1, int(round(np.median(event_counts)))) if event_counts else 1
    successes = len(qualifying_joint) if effective_events >= 2 else len(alternate)
    trials = len(path_union)
    q_model = min(0.35, max(0.02, successes / max(1, trials)))
    error_probability = max(1e-12, error_rate**effective_events)
    log10_lr = (
        _binomial_log_likelihood(successes, trials, q_model)
        - _binomial_log_likelihood(successes, trials, error_probability)
    ) / math.log(10) if trials else 0.0

    event_fragment_ids = {
        str(event_id): sorted(fragments)
        for event_id, fragments in scan["event_fragments"].items()
    }
    event_span = (
        max(event_centers.values()) - min(event_centers.values())
        if len(event_centers) >= 2
        else 0.0
    )
    candidate["path_evidence"] = {
        "events": events,
        "event_count": len(events),
        "event_span_bp": float(event_span),
        "event_fragment_ids": event_fragment_ids,
        "joint_phased_fragment_ids": sorted(qualifying_joint),
        "joint_phased_fragments": len(qualifying_joint),
        "joint_mate_counts": {str(k): int(v) for k, v in scan["joint_mates"].items()},
        "joint_orientation_counts": dict(scan["joint_orientations"]),
        "path_fragment_ids": {
            key: sorted(value) for key, value in groups.items()
        },
        "alternate_fragments": len(alternate),
        "dominant_fragments": len(dominant),
        "fragment_ratio_abundance": float(q),
        "left_alternate_fragments": len(groups["alternate_left"]),
        "right_alternate_fragments": len(groups["alternate_right"]),
        "left_fraction": float(q_left),
        "right_fraction": float(q_right),
        "side_fraction_difference": float(abs(q_left - q_right)),
        "incoming_flank_fragments": incoming,
        "split_path_fragments": split,
        "outgoing_flank_fragments": outgoing,
        "mass_residual": float(mass_residual),
        "band_width_cv": band_cv,
        "effective_error_events": effective_events,
        "error_probability": error_probability,
        "log10_haplotype_vs_error": float(log10_lr),
    }
    return candidate


def candidate_passes_path(candidate: dict, config: PathConfig) -> tuple[bool, list[str]]:
    reasons = []
    if not candidate.get("base_called", False):
        reasons.append("base_local_call")
    evidence = candidate["path_evidence"]
    if config.phasing:
        mates = evidence["joint_mate_counts"]
        orientations = evidence["joint_orientation_counts"]
        diversity = (
            int(mates.get("1", 0)) > 0 and int(mates.get("2", 0)) > 0
        ) or (
            int(orientations.get("canonical", 0)) > 0
            and int(orientations.get("reverse", 0)) > 0
        )
        if not (
            evidence["event_count"] >= MIN_PHASE_EVENTS
            and evidence["event_span_bp"] >= MIN_PHASE_SPAN
            and evidence["joint_phased_fragments"] >= MIN_PHASE_FRAGMENTS
            and diversity
        ):
            reasons.append("phasing")
    if config.path_localization and not candidate["path_localization"]["compatible"]:
        reasons.append("path_localization")
    if config.error_likelihood and evidence["log10_haplotype_vs_error"] < MIN_LOG10_LR:
        reasons.append("error_likelihood")
    if config.band_conservation and not (
        evidence["left_alternate_fragments"] >= MIN_SIDE_FRAGMENTS
        and evidence["right_alternate_fragments"] >= MIN_SIDE_FRAGMENTS
        and evidence["side_fraction_difference"] <= MAX_SIDE_FRACTION_DIFFERENCE
        and evidence["mass_residual"] <= MAX_MASS_RESIDUAL
    ):
        reasons.append("band_conservation")
    return not reasons, reasons


def deduplicate_path_candidates(candidates: list[dict], config: PathConfig) -> list[dict]:
    ordered = sorted(
        (row for row in candidates if row.get("base_called", False)),
        key=lambda row: (row["chunk_group"], row["chunk_order"], row["chunk_id"]),
    )
    clusters: list[list[dict]] = []
    for row in ordered:
        if (
            not clusters
            or row["chunk_group"] != clusters[-1][-1]["chunk_group"]
            or row["chunk_order"] - clusters[-1][-1]["chunk_order"] > 2
        ):
            clusters.append([row])
        else:
            clusters[-1].append(row)
    representatives = []
    for cluster in clusters:
        eligible = [row for row in cluster if candidate_passes_path(row, config)[0]]
        if eligible:
            representatives.append(
                max(
                    eligible,
                    key=lambda row: (
                        row["evidence"]["score"],
                        row["path_evidence"]["joint_phased_fragments"],
                        row["evidence"]["path_length"],
                    ),
                )
            )
    return representatives


def fit_mandatory_shared_abundance(candidates: list[dict]) -> dict:
    eligible = [
        row
        for row in candidates
        if 0.02 <= row["path_evidence"]["fragment_ratio_abundance"] <= 0.35
    ]
    if len(eligible) < 3:
        return {
            "sample_call": False,
            "sample_abstain": True,
            "shared_fraction": None,
            "abundance_cv": None,
            "supporting_loci": 0,
        }
    best = None
    for seed_row in eligible:
        seed = seed_row["path_evidence"]["fragment_ratio_abundance"]
        tolerance = max(0.015, 0.25 * seed)
        group = [
            row
            for row in eligible
            if abs(row["path_evidence"]["fragment_ratio_abundance"] - seed)
            <= tolerance
        ]
        values = np.asarray(
            [row["path_evidence"]["fragment_ratio_abundance"] for row in group],
            dtype=float,
        )
        median = float(np.median(values))
        mad = float(np.median(np.abs(values - median)))
        ranking = (len(group), -mad, -median)
        if best is None or ranking > best[0]:
            best = (ranking, group, median)
    assert best is not None
    values = np.asarray(
        [row["path_evidence"]["fragment_ratio_abundance"] for row in best[1]],
        dtype=float,
    )
    shared = float(np.median(values))
    cv = float(np.std(values) / max(np.mean(values), 1e-9))
    called = len(values) >= 3 and cv <= 0.30
    return {
        "sample_call": called,
        "sample_abstain": not called,
        "shared_fraction": shared,
        "abundance_cv": cv,
        "supporting_loci": len(values),
    }


def evaluate_path_configuration(
    candidates: list[dict], config: PathConfig, callable_mb: float
) -> dict:
    representatives = deduplicate_path_candidates(candidates, config)
    eligible = [row for row in candidates if candidate_passes_path(row, config)[0]]
    abundance = fit_mandatory_shared_abundance(representatives)
    rejection_counts: Counter[str] = Counter()
    for candidate in candidates:
        _, reasons = candidate_passes_path(candidate, config)
        rejection_counts.update(reasons)
    truth_ids = sorted(
        {
            truth_id
            for row in eligible
            for truth_id in row.get("matched_truth", [])
        }
    )
    return {
        "configuration": config.name,
        "enabled_modules": config.enabled_modules,
        "eligible_candidates": len(eligible),
        "deduplicated_loci": len(representatives),
        "branch_signatures_per_callable_mb": len(representatives) / max(callable_mb, 1e-9),
        "matched_truth": truth_ids,
        "rejection_counts": dict(rejection_counts),
        **abundance,
    }


def permute_candidate_phasing(candidate: dict, seed: int) -> dict:
    """Destroy event co-occurrence while preserving every event's marginal count."""
    import copy

    output = copy.deepcopy(candidate)
    evidence = output["path_evidence"]
    universe = sorted(
        {
            fragment
            for fragments in evidence["event_fragment_ids"].values()
            for fragment in fragments
        }
    )
    rng = np.random.default_rng(seed)
    permuted: dict[str, list[str]] = {}
    for event_id, fragments in sorted(evidence["event_fragment_ids"].items()):
        if not universe:
            permuted[event_id] = []
            continue
        order = rng.permutation(universe)
        permuted[event_id] = sorted(order[: len(fragments)].tolist())
    fragment_events: dict[str, set[int]] = defaultdict(set)
    event_centers = {
        int(event["event_id"]): (event["alternate_start"] + event["alternate_end"]) / 2
        for event in evidence["events"]
    }
    for event_id, fragments in permuted.items():
        for fragment in fragments:
            fragment_events[fragment].add(int(event_id))
    joint = []
    for fragment, supported in fragment_events.items():
        positions = [event_centers[event_id] for event_id in supported]
        if len(positions) >= 2 and max(positions) - min(positions) >= MIN_PHASE_SPAN:
            joint.append(fragment)
    evidence["event_fragment_ids"] = permuted
    evidence["joint_phased_fragment_ids"] = sorted(joint)
    evidence["joint_phased_fragments"] = len(joint)
    # The permutation has no read/mate orientation meaning; require P to fail
    # unless genuine co-occurrence survives and is independently demonstrated.
    evidence["joint_mate_counts"] = {}
    evidence["joint_orientation_counts"] = {}
    return output
