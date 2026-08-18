"""Observed event/linkage classes and bounded sphere-search closure."""

from __future__ import annotations

import hashlib
import math
from collections import defaultdict
from dataclasses import dataclass, replace

from .fragment_frontier import FragmentFrontierConfig, _fragment_path_frontier
from .residual_path import EdgeKey, ResidualPathConfig, _best_path, _observed_graph
from .solver import PairObservation
from pilot import reverse_complement


@dataclass(frozen=True)
class EvidenceClosureConfig:
    minimum_edge_fragments: int = 2
    minimum_linked_edges: int = 2
    maximum_classes: int = 512


def _exact_corridor_edges(
    graph: dict,
    entrance: str,
    exit_node: str,
    path_edges: int,
) -> set[EdgeKey]:
    forward = [{entrance}]
    for _ in range(path_edges):
        forward.append({
            successor
            for node in forward[-1]
            for successor in graph.get(node, {})
        })
    predecessors: dict[str, set[str]] = defaultdict(set)
    for left, successors in graph.items():
        for right in successors:
            predecessors[right].add(left)
    backward = [{exit_node}]
    for _ in range(path_edges):
        backward.append({
            predecessor
            for node in backward[-1]
            for predecessor in predecessors.get(node, ())
        })
    corridor = set()
    for step in range(path_edges):
        remaining = path_edges - step - 1
        for left in forward[step]:
            for right in graph.get(left, {}):
                if right in backward[remaining]:
                    corridor.add((left, right))
    return corridor


def _class_id(kind: str, traces: tuple[tuple[EdgeKey, ...], ...]) -> str:
    payload = kind + "|" + "||".join(
        "|".join(f"{left}>{right}" for left, right in trace)
        for trace in traces
    )
    return hashlib.sha256(payload.encode("ascii")).hexdigest()


def _best_corridor_trace(
    sequence: str,
    corridor_specific: set[EdgeKey],
    kmer: int,
) -> tuple[EdgeKey, ...]:
    candidates = []
    for oriented in (sequence, reverse_complement(sequence)):
        trace = tuple(
            edge
            for index in range(len(oriented) - kmer + 1)
            if (edge := (
                oriented[index : index + kmer - 1],
                oriented[index + 1 : index + kmer],
            )) in corridor_specific
        )
        candidates.append(trace)
    return max(candidates, key=lambda trace: (len(trace), trace))


def build_observed_evidence_classes(
    pairs: list[PairObservation],
    entrance: str,
    exit_node: str,
    major_edges: set[EdgeKey],
    residual_config: ResidualPathConfig,
    closure_config: EvidenceClosureConfig | None = None,
) -> dict:
    """Return finite reachable edge and physical-fragment linkage classes."""
    closure_config = closure_config or EvidenceClosureConfig()
    if closure_config.minimum_edge_fragments < 2:
        raise ValueError("evidence edges must be replicated across fragments")
    if closure_config.minimum_linked_edges < 2:
        raise ValueError("linkage classes require at least two edges")
    if closure_config.maximum_classes < 1:
        raise ValueError("maximum classes must be positive")

    graph = _observed_graph(pairs, residual_config)
    corridor = _exact_corridor_edges(
        graph, entrance, exit_node, residual_config.path_edges
    )
    replicated = {
        edge
        for edge in corridor - major_edges
        if len(graph[edge[0]][edge[1]].fragments)
        >= closure_config.minimum_edge_fragments
    }
    classes = []
    for edge in sorted(replicated):
        traces = ((edge,),)
        classes.append({
            "class_id": _class_id("replicated_edge", traces),
            "kind": "replicated_edge",
            "traces": [list(trace) for trace in traces],
            "edges": [edge],
            "edge_count": 1,
            "supporting_fragment_count": len(graph[edge[0]][edge[1]].fragments),
        })

    collapsed_linkages: dict[tuple[tuple[EdgeKey, ...], ...], list[str]] = defaultdict(list)
    linkage_specific_counts: dict[tuple[tuple[EdgeKey, ...], ...], int] = {}
    for pair in pairs:
        sequences = (pair.r1, pair.r2)
        specific_traces = tuple(
            _best_corridor_trace(sequence, replicated, residual_config.kmer)
            for sequence in sequences
        )
        if not any(specific_traces):
            continue
        corridor_traces = tuple(
            _best_corridor_trace(sequence, corridor, residual_config.kmer)
            for sequence in sequences
        )
        # If only one mate crosses a replicated event, retain an observed
        # corridor trace from the other mate as a placement anchor.  This turns
        # the physical fragment and its insert interval into a real linkage
        # constraint instead of discarding the otherwise shared mate.
        traces = tuple(
            specific or anchor
            for specific, anchor in zip(
                specific_traces, corridor_traces, strict=True
            )
            if specific or anchor
        )
        specific_count = sum(len(trace) for trace in specific_traces)
        if sum(len(trace) for trace in traces) >= closure_config.minimum_linked_edges:
            collapsed_linkages[traces].append(pair.pair_id)
            linkage_specific_counts[traces] = specific_count
    for traces, fragments in sorted(collapsed_linkages.items()):
        flattened = tuple(edge for trace in traces for edge in trace)
        classes.append({
            "class_id": _class_id("fragment_linkage", traces),
            "kind": "fragment_linkage",
            "traces": [list(trace) for trace in traces],
            "edges": list(flattened),
            "edge_count": len(flattened),
            "specific_edge_count": linkage_specific_counts[traces],
            "supporting_fragment_count": len(fragments),
            "supporting_fragment_ids": sorted(fragments),
            "mate_trace_count": len(traces),
        })

    classes.sort(key=lambda row: (row["kind"], row["class_id"]))
    truncated = len(classes) > closure_config.maximum_classes
    retained = classes[: closure_config.maximum_classes]
    return {
        "status": "class_limit_exceeded" if truncated else "classes_built",
        "reason": "observed_class_count_exceeds_bound" if truncated else None,
        "classes": retained,
        "class_count": len(classes),
        "retained_class_count": len(retained),
        "replicated_edge_class_count": sum(
            row["kind"] == "replicated_edge" for row in retained
        ),
        "fragment_linkage_class_count": sum(
            row["kind"] == "fragment_linkage" for row in retained
        ),
        "corridor_edge_count": len(corridor),
        "class_limit_exceeded": truncated,
        "truth_or_reference_used": False,
        "reference_candidate_count": 0,
    }


def audit_completed_evidence_closure(rows: list[dict], evidence: dict) -> dict:
    class_rows = evidence["classes"]
    covered_by: dict[str, list[str]] = defaultdict(list)
    for row in rows:
        candidate_edges = list(map(tuple, row["edges"]))
        digest = hashlib.sha256(row["sequence"].encode("ascii")).hexdigest()
        for evidence_class in class_rows:
            traces = [
                tuple(map(tuple, trace)) for trace in evidence_class.get(
                    "traces", [evidence_class["edges"]]
                )
            ]
            if all(_is_ordered_subsequence(trace, candidate_edges) for trace in traces):
                covered_by[evidence_class["class_id"]].append(digest)
    uncovered = [
        row["class_id"] for row in class_rows if not covered_by[row["class_id"]]
    ]
    closed = bool(class_rows) and not uncovered and not evidence["class_limit_exceeded"]
    return {
        "status": "evidence_closed" if closed else "search_incomplete_ambiguous",
        "reason": (
            "all_reachable_observed_classes_have_completed_paths"
            if closed
            else "reachable_observed_classes_lack_completed_paths"
        ),
        "evidence_closed": closed,
        "required_class_count": len(class_rows),
        "covered_class_count": len(class_rows) - len(uncovered),
        "uncovered_class_ids": uncovered,
        "class_coverage_fraction": (
            (len(class_rows) - len(uncovered)) / len(class_rows) if class_rows else 0.0
        ),
        "completed_path_count": len(rows),
        "class_path_membership": dict(sorted(covered_by.items())),
        "truth_or_reference_used": False,
        "reference_candidate_count": 0,
    }


def _advance_trace_progress(
    traces: tuple[tuple[EdgeKey, ...], ...],
    progress: tuple[int, ...],
    edge: EdgeKey,
) -> tuple[int, ...]:
    return tuple(
        value + 1 if value < len(trace) and edge == trace[value] else value
        for trace, value in zip(traces, progress, strict=True)
    )


def _trace_language_summary(
    graph: dict,
    entrance: str,
    exit_node: str,
    path_edges: int,
    traces: tuple[tuple[EdgeKey, ...], ...],
) -> dict:
    """Count compatible walks with an exact product automaton, capped at two."""
    initial_progress = tuple(0 for _ in traces)
    states: dict[tuple[str, tuple[int, ...]], tuple[int, tuple[str, ...]]] = {
        (entrance, initial_progress): (1, (entrance,))
    }
    peak_states = 1
    for _step in range(path_edges):
        following: dict[
            tuple[str, tuple[int, ...]], tuple[int, tuple[str, ...]]
        ] = {}
        for (node, progress), (count, witness) in states.items():
            for successor in graph.get(node, {}):
                edge = (node, successor)
                advanced = _advance_trace_progress(traces, progress, edge)
                key = (successor, advanced)
                old_count, old_witness = following.get(key, (0, ()))
                new_witness = witness + (successor,)
                selected_witness = (
                    new_witness
                    if not old_witness or new_witness < old_witness
                    else old_witness
                )
                following[key] = (min(2, old_count + count), selected_witness)
        states = following
        peak_states = max(peak_states, len(states))
    complete_progress = tuple(len(trace) for trace in traces)
    accepted = [
        value
        for (node, progress), value in states.items()
        if node == exit_node and progress == complete_progress
    ]
    count = min(2, sum(value[0] for value in accepted))
    witnesses = sorted(value[1] for value in accepted if value[1])
    witness_sequence = None
    if witnesses:
        nodes = witnesses[0]
        witness_sequence = nodes[0] + "".join(node[-1] for node in nodes[1:])
    return {
        "compatible_path_count_capped": count,
        "language_status": (
            "unrepresented" if count == 0 else "unique" if count == 1 else "multiple"
        ),
        "unique_identity": count == 1,
        "witness_sequence": witness_sequence,
        "product_automaton_peak_states": peak_states,
        "rank_pruning_used": False,
    }


def certify_evidence_languages(evidence: dict) -> dict:
    classes = evidence["classes"]
    uncovered = [
        row["class_id"]
        for row in classes
        if row["language"]["compatible_path_count_capped"] == 0
    ]
    linkages = [row for row in classes if row["kind"] == "fragment_linkage"]
    ambiguous_linkages = [
        row["class_id"]
        for row in linkages
        if row["language"]["compatible_path_count_capped"] > 1
    ]
    unique_linkage_witnesses = {
        row["language"]["witness_sequence"]
        for row in linkages
        if row["language"]["compatible_path_count_capped"] == 1
    }
    closed = bool(classes) and not uncovered and not evidence["class_limit_exceeded"]
    identity_allowed = bool(
        closed
        and linkages
        and not ambiguous_linkages
        and len(unique_linkage_witnesses) == 1
    )
    if not classes:
        status = "no_replicated_event_evidence"
        reason = "no_observed_replicated_non_major_event_class"
    elif not closed:
        status = "search_incomplete_ambiguous"
        reason = "observed_evidence_language_unrepresented"
    elif identity_allowed:
        status = "evidence_closed_unique_identity"
        reason = "all_linkage_languages_share_one_unique_path"
    elif linkages:
        status = "evidence_closed_multi_explanation"
        reason = "evidence_is_closed_but_path_identity_is_not_unique"
    else:
        status = "evidence_closed_event_only"
        reason = "replicated_events_have_no_physical_fragment_linkage_class"
    return {
        "status": status,
        "reason": reason,
        "evidence_closed": closed,
        "identity_emission_allowed": identity_allowed,
        "uncovered_class_ids": uncovered,
        "ambiguous_linkage_class_ids": ambiguous_linkages,
        "linkage_class_count": len(linkages),
        "unique_linkage_witness_count": len(unique_linkage_witnesses),
        "unique_identity_sequence": (
            next(iter(unique_linkage_witnesses)) if identity_allowed else None
        ),
        "rank_pruning_used_for_certificate": False,
        "truth_or_reference_used": False,
        "reference_candidate_count": 0,
    }


def _is_ordered_subsequence(
    trace: tuple[EdgeKey, ...], candidate_edges: list[EdgeKey]
) -> bool:
    matched = 0
    for edge in candidate_edges:
        if matched < len(trace) and edge == trace[matched]:
            matched += 1
    return matched == len(trace)


def propose_evidence_closed_frontier(
    pairs: list[PairObservation],
    entrance: str,
    exit_node: str,
    residual_config: ResidualPathConfig,
    frontier_config: FragmentFrontierConfig | None = None,
    closure_config: EvidenceClosureConfig | None = None,
) -> dict:
    """Propose paths while reserving every observed evidence-progress state."""
    frontier_config = frontier_config or FragmentFrontierConfig(
        portfolio_beam_width=768,
        maximum_paths=1024,
        maximum_evidence_states=4096,
    )
    closure_config = closure_config or EvidenceClosureConfig()
    certificate = certify_observed_evidence_closure(
        pairs, entrance, exit_node, residual_config, closure_config
    )
    major_sequence = certificate["major_path"]
    if major_sequence is None:
        return certificate
    graph = _observed_graph(pairs, residual_config)
    major_edges = set(certificate["major_edges"])
    major_states = certificate["expanded_states"]
    evidence = certificate["evidence"]
    language_certificate = certificate["closure"]
    configured = replace(
        frontier_config,
        evidence_class_edges=tuple(
            tuple(map(tuple, row["edges"])) for row in evidence["classes"]
        ),
        evidence_class_traces=tuple(
            tuple(tuple(map(tuple, trace)) for trace in row["traces"])
            for row in evidence["classes"]
        ),
    )
    rows, frontier_states, peak_states, diagnostics = _fragment_path_frontier(
        graph,
        entrance,
        exit_node,
        major_edges,
        residual_config,
        configured,
    )
    rows = [row for row in rows if row["sequence"] != major_sequence]
    for rank, row in enumerate(rows, 1):
        row["proposal_rank"] = rank
    completed_path_audit = audit_completed_evidence_closure(rows, evidence)
    closure = dict(language_certificate)
    closure["ranked_frontier_diagnostic"] = completed_path_audit
    if diagnostics["evidence_reservation_cap_hit"]:
        closure.update({
            "status": "search_incomplete_ambiguous",
            "reason": "evidence_progress_state_bound_exceeded",
            "evidence_closed": False,
        })
    return {
        "status": closure["status"],
        "reason": closure["reason"],
        "major_path": major_sequence,
        "rows": rows,
        "path_count": len(rows),
        "evidence": evidence,
        "closure": closure,
        "expanded_states": major_states + frontier_states,
        "portfolio_peak_states": peak_states,
        **diagnostics,
        "reference_candidate_count": 0,
    }


def certify_observed_evidence_closure(
    pairs: list[PairObservation],
    entrance: str,
    exit_node: str,
    residual_config: ResidualPathConfig,
    closure_config: EvidenceClosureConfig | None = None,
) -> dict:
    """Certify observed path languages exactly, without ranked path pruning."""
    closure_config = closure_config or EvidenceClosureConfig()
    graph = _observed_graph(pairs, residual_config)
    major, major_states = _best_path(
        graph,
        entrance,
        exit_node,
        residual_config,
        lambda _edge, observed: math.log1p(len(observed.fragments)),
    )
    if major is None:
        return {
            "status": "search_incomplete_ambiguous",
            "reason": "no_complete_major_path",
            "major_path": None,
            "rows": [],
            "evidence": None,
            "closure": None,
            "expanded_states": major_states,
            "reference_candidate_count": 0,
        }
    evidence = build_observed_evidence_classes(
        pairs,
        entrance,
        exit_node,
        set(major["edges"]),
        residual_config,
        closure_config,
    )
    for evidence_class in evidence["classes"]:
        traces = tuple(
            tuple(map(tuple, trace)) for trace in evidence_class["traces"]
        )
        evidence_class["language"] = _trace_language_summary(
            graph,
            entrance,
            exit_node,
            residual_config.path_edges,
            traces,
        )
    language_certificate = certify_evidence_languages(evidence)
    return {
        "status": language_certificate["status"],
        "reason": language_certificate["reason"],
        "major_path": major["sequence"],
        "major_edges": major["edges"],
        "rows": [],
        "path_count": 0,
        "evidence": evidence,
        "closure": language_certificate,
        "expanded_states": major_states,
        "portfolio_peak_states": 0,
        "reference_candidate_count": 0,
    }
