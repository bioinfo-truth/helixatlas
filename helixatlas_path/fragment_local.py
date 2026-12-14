"""Bounded fragment-first endpoint-context mechanism, not a genome solver.

Raw observed reads license contexts; they are never assembled or used as a
reference genome.  A context is conditional on an exact seed-read occurrence.
Independent fragment observations profile over their mutually exclusive local
placements.  Finite mismatch/insert evidence refines classes, never deletes
members; unobserved sequence and unassessed evidence remain explicit.
"""
from __future__ import annotations

import hashlib
import itertools
import math
from dataclasses import dataclass, replace

from pilot import reverse_complement
from .raw_read_soft_factors import RawReadWalk
from .solver import PairObservation
from .sphere_automaton import sequence_to_kmer_walk


@dataclass(frozen=True)
class FragmentLocalConfig:
    k: int = 3
    extension_bases: int = 5
    max_interpretations: int = 256
    max_joint_placements: int = 4096
    fallback_phred: int = 20
    expected_insert: float = 300.0
    insert_sd: float = 30.0
    artifact_floor: float = 0.05

    def __post_init__(self):
        for value in (self.k, self.extension_bases, self.max_interpretations,
                      self.fallback_phred, self.max_joint_placements):
            if type(value) is not int:
                raise ValueError("integer resource/read parameters required")
        if self.k < 1 or self.extension_bases < 0 or self.max_interpretations < 1 or self.max_joint_placements < 1:
            raise ValueError("invalid local resource bounds")
        if not 1 <= self.fallback_phred <= 93:
            raise ValueError("fallback phred must be in [1, 93]")
        geometry = (self.expected_insert, self.insert_sd, self.artifact_floor)
        try:
            finite = all(type(x) in (int, float) and math.isfinite(x) for x in geometry)
        except OverflowError:
            finite = False
        if not finite:
            raise ValueError("finite numeric geometry parameters required")
        if self.expected_insert <= 0 or self.insert_sd <= 0 or not 0 < self.artifact_floor < 1:
            raise ValueError("invalid soft insert model")


@dataclass(frozen=True, order=True)
class ContextOccurrence:
    observation_id: str
    molecule_id: str
    seed_offset: int
    context_start: int
    context_end: int


@dataclass(frozen=True)
class EndpointContext:
    sequence: str
    seed_start: int
    seed_sequence: str
    occurrences: tuple[ContextOccurrence, ...]

    def signature(self):
        # IDs are provenance, never candidate multiplicity or biological identity.
        return (self.sequence, self.seed_start, self.seed_sequence)

    def frontier(self, k):
        return (self.sequence[:k], self.sequence[-k:])


@dataclass(frozen=True)
class SymbolicBridge:
    left_node: str
    right_node: str
    status: str = "unsequenced"
    sequence: None = None


@dataclass(frozen=True)
class FragmentSkeleton:
    molecule_id: str
    first_read: RawReadWalk
    second_read: RawReadWalk
    bridge: SymbolicBridge


@dataclass(frozen=True)
class LocalInterpretation:
    interpretation_id: str
    first: EndpointContext
    second: EndpointContext
    # Only distances lifted from the SAME raw observation have a shared frame.
    observed_frame_inserts: tuple[int, ...]


@dataclass(frozen=True)
class ReadContextPlacement:
    mate: str
    endpoint_index: int
    anchor_in_read: int
    relative_start: int
    raw_frame_starts: tuple[tuple[str, int], ...]
    log_weight: float
    compared_bases: int
    mismatches: int


@dataclass(frozen=True)
class JointContextPlacement:
    first: ReadContextPlacement | None
    second: ReadContextPlacement | None
    relation_status: str
    implied_inserts: tuple[int, ...]
    log_weight: float


@dataclass(frozen=True)
class MoleculeResponse:
    molecule_id: str
    interpretation_id: str
    log_weight: float
    applicability: str
    compared_bases: int
    mismatches: int
    joint_placements: tuple[JointContextPlacement, ...] = ()


@dataclass(frozen=True)
class ObservationalClass:
    member_ids: tuple[str, ...]
    response_signature: tuple[tuple[str, str, float], ...]
    future_frontiers: tuple[tuple[str, str], tuple[str, str]]


@dataclass(frozen=True)
class FragmentLocalProblem:
    skeleton: FragmentSkeleton
    config: FragmentLocalConfig
    basis_pairs: tuple[PairObservation, ...]
    basis_reads: tuple[RawReadWalk, ...]
    interpretations: tuple[LocalInterpretation, ...]
    evidence: tuple[PairObservation, ...]
    responses: tuple[MoleculeResponse, ...]
    classes: tuple[ObservationalClass, ...]
    status: str
    required_interpretations: int
    conflict_molecule_ids: tuple[str, ...] = ()
    required_joint_placements: int = 0
    interpretation_scope: str = "conditional_endpoint_context"
    seed_origin_status: str = "unresolved"
    genome_copy_status: str = "unresolved"


def _canonical(pairs, config):
    output = {}
    for pair in pairs:
        if not isinstance(pair.pair_id, str) or not pair.pair_id:
            raise ValueError("nonempty physical molecule id required")
        for seq, quality in ((pair.r1, pair.q1), (pair.r2, pair.q2)):
            if not isinstance(seq, str) or seq != seq.upper():
                raise ValueError("canonical uppercase reads required")
            sequence_to_kmer_walk(seq, config.k)
            if not isinstance(quality, str) or (quality and len(quality) != len(seq)):
                raise ValueError("quality must be empty or match read length")
            if any(not 33 <= ord(char) <= 126 for char in quality):
                raise ValueError("invalid phred encoding")
        if pair.pair_id in output and output[pair.pair_id] != pair:
            raise ValueError("one molecule id has conflicting read content")
        output[pair.pair_id] = pair
    return tuple(output[key] for key in sorted(output))


def _reads(pair, config):
    # Stored mate=R2 has library orientation; local R2 is reverse-complemented.
    return tuple(RawReadWalk(f"{pair.pair_id}/{mate}", pair.pair_id, mate,
                            sequence, quality, sequence_to_kmer_walk(sequence, config.k))
                 for mate, sequence, quality in
                 (("R1", pair.r1, pair.q1),
                  ("R2", reverse_complement(pair.r2), pair.q2[::-1])))


def _occurrences(sequence, query):
    start = sequence.find(query)
    while start >= 0:
        yield start
        start = sequence.find(query, start + 1)


def _contexts(seed, reads, config):
    grouped = {}
    for read in reads:
        for offset in _occurrences(read.sequence, seed.sequence):
            begin = max(0, offset - config.extension_bases)
            end = min(len(read.sequence), offset + len(seed.sequence) + config.extension_bases)
            key = (read.sequence[begin:end], offset - begin, seed.sequence)
            grouped.setdefault(key, set()).add(ContextOccurrence(
                read.observation_id, read.molecule_id, offset, begin, end))
    if not grouped:
        return (EndpointContext(seed.sequence, 0, seed.sequence, ()),)
    return tuple(EndpointContext(*key, tuple(sorted(grouped[key]))) for key in sorted(grouped))


def _inserts(first, second):
    return tuple(sorted({right.seed_offset + len(second.seed_sequence) - left.seed_offset
                         for left in first.occurrences for right in second.occurrences
                         if left.observation_id == right.observation_id}))


def _read_placements(read, contexts, config):
    profiles = []
    for endpoint_index, context in enumerate(contexts):
        for anchor in _occurrences(read.sequence, context.seed_sequence):
            displacement = context.seed_start - anchor
            weight = 0.0
            compared = mismatches = 0
            for i, base in enumerate(read.sequence):
                position = i + displacement
                if not 0 <= position < len(context.sequence):
                    continue
                compared += 1
                if base != context.sequence[position]:
                    mismatches += 1
                    q = ord(read.quality[i]) - 33 if read.quality else config.fallback_phred
                    error = min(0.75, 10 ** (-q / 10))
                    weight += math.log((error / 3) / (1 - error))
            frames = tuple(sorted({(o.observation_id, o.context_start + displacement)
                                   for o in context.occurrences}))
            profiles.append(ReadContextPlacement(read.mate, endpoint_index, anchor,
                displacement, frames, weight, compared, mismatches))
    return tuple(profiles)


def _insert_weight(distance, config):
    # Multiplication reaches infinity safely, whereas huge_float ** 2 raises.
    z = (distance - config.expected_insert) / config.insert_sd
    return math.log(config.artifact_floor + (1 - config.artifact_floor) *
                    math.exp(-0.5 * z * z))


def _response(pair, interpretation, config):
    reads = _reads(pair, config)
    contexts = (interpretation.first, interpretation.second)
    first = _read_placements(reads[0], contexts, config)
    second = _read_placements(reads[1], contexts, config)
    required = max(1, len(first)) * max(1, len(second))
    if required > config.max_joint_placements:
        return None, required
    joint = []
    for left, right in itertools.product(first or (None,), second or (None,)):
        weight = (left.log_weight if left else 0.0) + (right.log_weight if right else 0.0)
        inserts = ()
        if left and right:
            inserts = tuple(sorted({right_start + len(reads[1].sequence) - left_start
                for left_frame, left_start in left.raw_frame_starts
                for right_frame, right_start in right.raw_frame_starts
                if left_frame == right_frame}))
        if inserts:
            weight += max(_insert_weight(distance, config) for distance in inserts)
            relation = "observed_frame_soft_geometry"
        else:
            relation = "symbolic_unresolved"  # Independent endpoint fits do not prove linkage.
        joint.append(JointContextPlacement(left, right, relation, inserts, weight))
    # All mutually exclusive placements stay auditable. Max is a compatibility
    # profile, not a calibrated marginal likelihood, and earns no layout bonus.
    winner = max(joint, key=lambda j: (j.log_weight,
        sum(p.compared_bases for p in (j.first, j.second) if p)))
    compared = sum(p.compared_bases for p in (winner.first, winner.second) if p)
    mismatches = sum(p.mismatches for p in (winner.first, winner.second) if p)
    applicable = bool(first or second)
    return winner.log_weight, compared, mismatches, applicable, tuple(joint)


def _evaluate(problem):
    if problem.status == "resource_unresolved":
        return problem
    responses = []
    required_joint = 0
    for pair in problem.evidence:
        for interpretation in problem.interpretations:
            result = _response(pair, interpretation, problem.config)
            if result[0] is None:
                return replace(problem, responses=(), classes=(), status="resource_unresolved",
                    required_joint_placements=required_joint + result[1], conflict_molecule_ids=())
            weight, compared, mismatches, applicable, joint = result
            required_joint += len(joint)
            if required_joint > problem.config.max_joint_placements:
                return replace(problem, responses=(), classes=(), status="resource_unresolved",
                    required_joint_placements=required_joint, conflict_molecule_ids=())
            responses.append(MoleculeResponse(pair.pair_id, interpretation.interpretation_id,
                weight, "assessed" if applicable else "neutral", compared, mismatches, joint))
    index = {(r.molecule_id, r.interpretation_id): r for r in responses}
    groups = {}
    for interpretation in problem.interpretations:
        signature = tuple((pair.pair_id, index[pair.pair_id, interpretation.interpretation_id].applicability,
                           index[pair.pair_id, interpretation.interpretation_id].log_weight)
                          for pair in problem.evidence)
        frontiers = (interpretation.first.frontier(problem.config.k),
                     interpretation.second.frontier(problem.config.k))
        groups.setdefault((signature, frontiers), []).append(interpretation.interpretation_id)
    classes = tuple(ObservationalClass(tuple(sorted(ids)), sig, frontier)
                    for (sig, frontier), ids in sorted(groups.items()))
    # Opposed per-molecule profiles remain a conflict, never a hard winner.
    preferred = []
    all_ids = {i.interpretation_id for i in problem.interpretations}
    for pair in problem.evidence:
        rows = [r for r in responses if r.molecule_id == pair.pair_id]
        maximum = max(r.log_weight for r in rows)
        winners = {r.interpretation_id for r in rows if r.log_weight == maximum}
        if winners != all_ids:
            preferred.append((pair.pair_id, winners))
    conflict = bool(preferred) and not set.intersection(*(ids for _, ids in preferred))
    return replace(problem, responses=tuple(responses), classes=classes,
                   required_joint_placements=required_joint,
                   status="conflicting_evidence_unresolved" if conflict else "complete_local",
                   conflict_molecule_ids=tuple(p for p, _ in preferred) if conflict else ())


def build_fragment_local_problem(seed: PairObservation, observed_pairs=(),
                                 config: FragmentLocalConfig | None = None):
    """Create seed-local placements from unassembled raw-read occurrences.

    ``observed_pairs`` license a conditional local language and remain retained
    as provenance. Their compatibility opinion is deliberately deferred until explicitly
    supplied to ``refine_fragment_local_problem``. This separates observation
    discovery from evidence ownership; construction alone is not a vote.
    """
    config = config or FragmentLocalConfig()
    basis = _canonical((seed, *observed_pairs), config)
    seed_reads = _reads(seed, config)
    reads = tuple(read for pair in basis for read in _reads(pair, config))
    skeleton = FragmentSkeleton(seed.pair_id, *seed_reads,
        SymbolicBridge(seed_reads[0].sphere_walk[-1], seed_reads[1].sphere_walk[0]))
    # Seed-only read contexts are fallback, not extra placements competing with
    # the observed extensions. Never use donor identity to distinguish contexts.
    other_reads = tuple(read for read in reads if read.molecule_id != seed.pair_id)
    first = _contexts(seed_reads[0], other_reads, config)
    second = _contexts(seed_reads[1], other_reads, config)
    required = len(first) * len(second)
    interpretations = []
    if required <= config.max_interpretations:
        for left, right in itertools.product(first, second):
            identity = hashlib.sha256(repr((left.signature(), right.signature())).encode()).hexdigest()[:20]
            interpretations.append(LocalInterpretation(identity, left, right, _inserts(left, right)))
    problem = FragmentLocalProblem(skeleton, config, basis, reads, tuple(interpretations),
        (seed,), (), (), "resource_unresolved" if required > config.max_interpretations
        else "complete_local", required)
    return _evaluate(problem)


def refine_fragment_local_problem(problem: FragmentLocalProblem, new_evidence):
    """Soft refinement of existing contexts; no evidence-label placement API.

    This compatibility opinion is conditional on co-location with the tested
    context. It never establishes the seed molecule's physical copy origin.
    Candidate growth is deliberately NOT implemented. Reads lacking a full
    seed anchor are neutral and retained. Biological mismatches cannot delete
    a candidate. A cap result stays unresolved instead of scoring a prefix.
    """
    new_evidence = tuple(new_evidence)
    merged = _canonical((*problem.basis_pairs, *problem.evidence, *new_evidence), problem.config)
    requested_ids = {p.pair_id for p in (*problem.evidence, *new_evidence)}
    evidence = tuple(p for p in merged if p.pair_id in requested_ids)
    return _evaluate(replace(problem, evidence=evidence))
