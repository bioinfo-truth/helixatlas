"""Seed-relative observed neighborhoods over an implicit sphere.

A bounded conditional relation oracle, not assembly or a genome/copy solver.
Unknown legal shifts are retained. Observed paths, latent placements and joint
fragment ownership stay separate; conditional response partitions never settle
molecular origin. Only literal raw-read steps are called observed relations.
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass

from .fragment_local import (
    FragmentLocalConfig, FragmentSkeleton, SymbolicBridge, _canonical, _reads,
)
from .raw_read_soft_factors import RawReadWalk
from .solver import PairObservation


def implicit_neighbors(node: str, direction: str = "outgoing") -> tuple[str, ...]:
    """All four sphere-licensed neighbors, regardless of observed support."""
    if not isinstance(node, str) or not node or set(node) - set("ACGT"):
        raise ValueError("node must be a nonempty uppercase ACGT k-mer")
    if direction not in ("outgoing", "incoming"):
        raise ValueError("direction must be outgoing or incoming")
    return tuple(node[1:] + base if direction == "outgoing" else base + node[:-1]
                 for base in "ACGT")


def implicit_successors(node: str) -> tuple[str, ...]:
    return implicit_neighbors(node)


@dataclass(frozen=True)
class NeighborhoodConfig:
    k: int = 3
    radius: int = 8
    max_regions: int = 512
    max_placements: int = 2048
    max_joint_layouts: int = 4096
    max_combinations: int = 256
    max_evaluations: int = 65536
    fallback_phred: int = 20
    expected_insert: float = 300.0
    insert_sd: float = 30.0
    artifact_floor: float = 0.05

    def __post_init__(self):
        for name in ("k", "radius", "max_regions", "max_placements",
                     "max_joint_layouts", "max_combinations", "max_evaluations", "fallback_phred"):
            value = getattr(self, name)
            if type(value) is not int or value < (0 if name == "radius" else 1):
                raise ValueError("invalid integer neighborhood/resource parameter")
        # Reuse the existing read/geometry validation contract.
        self.read_config()

    def read_config(self):
        return FragmentLocalConfig(k=self.k, fallback_phred=self.fallback_phred,
            expected_insert=self.expected_insert, insert_sd=self.insert_sd,
            artifact_floor=self.artifact_floor)


@dataclass(frozen=True, order=True)
class RegionId:
    seed_mate: str
    offset: int
    node: str

    def __post_init__(self):
        if self.seed_mate not in ("R1", "R2") or type(self.offset) is not int:
            raise ValueError("region requires R1/R2 frame and integer offset")
        implicit_neighbors(self.node)

    @property
    def frame(self):
        return self.seed_mate


RegionKey = RegionId


@dataclass(frozen=True, order=True)
class NeighborQuery:
    region: RegionId
    direction: str = "outgoing"

    def __post_init__(self):
        if not isinstance(self.region, RegionId):
            raise ValueError("query requires a RegionId")
        if self.direction not in ("incoming", "outgoing"):
            raise ValueError("invalid neighbor query direction")


@dataclass(frozen=True, order=True)
class NeighborRegion:
    region_id: RegionId
    legal_successors: tuple[str, ...]
    legal_predecessors: tuple[str, ...]


@dataclass(frozen=True, order=True)
class SeedRelativePlacement:
    molecule_id: str
    observation_id: str
    mate: str
    seed_mate: str
    start: int
    # (read kmer index, seed kmer index). Same offset anchors are one placement.
    anchors: tuple[tuple[int, int], ...]


@dataclass(frozen=True, order=True)
class ObservedRelation:
    region_id: RegionId
    neighbor: str
    direction: str
    observation_id: str
    molecule_id: str
    placement: SeedRelativePlacement
    read_index: int

    @property
    def successor(self):
        return self.neighbor


@dataclass(frozen=True, order=True)
class ObservedPathlet:
    observation_id: str
    placement: SeedRelativePlacement
    regions: tuple[RegionId, ...]


@dataclass(frozen=True, order=True)
class Residual:
    molecule_id: str
    observation_id: str
    reason: str
    placement: SeedRelativePlacement | None = None


@dataclass(frozen=True, order=True)
class JointLayout:
    molecule_id: str
    first: SeedRelativePlacement | None
    second: SeedRelativePlacement | None
    relation_status: str
    implied_insert: int | None
    geometry_log_weight: float


@dataclass(frozen=True)
class NeighborhoodProblem:
    skeleton: FragmentSkeleton
    config: NeighborhoodConfig
    observations: tuple[PairObservation, ...]
    reads: tuple[RawReadWalk, ...]
    regions: tuple[NeighborRegion, ...]
    placements: tuple[SeedRelativePlacement, ...]
    observed_relations: tuple[ObservedRelation, ...]
    observed_pathlets: tuple[ObservedPathlet, ...]
    joint_layouts: tuple[JointLayout, ...]
    residuals: tuple[Residual, ...]
    status: str
    resource_stage: str | None = None
    resource_required_lower_bound: int = 0
    seed_origin_status: str = "unresolved"
    genome_copy_status: str = "unresolved"
    scope: str = "conditional_seed_relative"


@dataclass(frozen=True, order=True)
class BaseEmission:
    observation_id: str
    read_base_index: int
    observed_base: str
    phred: int
    log_weight: float


@dataclass(frozen=True)
class MolecularBaseAtom:
    seed_mate: str
    coordinate: int
    expected_base: str
    emissions: tuple[BaseEmission, ...]
    log_weight: float


@dataclass(frozen=True)
class LayoutOpinion:
    layout: JointLayout
    covered_queries: tuple[NeighborQuery, ...]
    applicability: str
    log_weight: float | None
    evidence_atoms: tuple[MolecularBaseAtom, ...] = ()
    out_of_range_queries: tuple[NeighborQuery, ...] = ()


@dataclass(frozen=True)
class NeighborMoleculeResponse:
    molecule_id: str
    log_weight: float
    applicability: str
    layout_opinions: tuple[LayoutOpinion, ...]


@dataclass(frozen=True)
class NeighborCombination:
    neighbors: tuple[str, ...]
    status: str
    responses: tuple[NeighborMoleculeResponse, ...]
    logical_reason: str | None = None

    @property
    def successors(self):
        return self.neighbors


@dataclass(frozen=True)
class NeighborResponseClass:
    # Retain every target/placement state, not a structural node quotient.
    members: tuple[tuple[str, ...], ...]
    response_signature: tuple[tuple[str, str, float], ...]


@dataclass(frozen=True)
class NeighborEvaluation:
    queries: tuple[NeighborQuery, ...]
    combinations: tuple[NeighborCombination, ...]
    classes: tuple[NeighborResponseClass, ...]
    status: str
    required_combinations: int
    conflict_molecule_ids: tuple[str, ...] = ()
    required_evaluations: int = 0
    scope: str = "conditional_joint_region_coverage"

    @property
    def region_ids(self):
        return tuple(q.region for q in self.queries)


def _soft_insert(distance, config):
    z = (distance - config.expected_insert) / config.insert_sd
    return math.log(config.artifact_floor + (1 - config.artifact_floor) * math.exp(-0.5 * z * z))


def _placements(read, seed_reads):
    grouped = {}
    seed_index = {}
    for seed in seed_reads:
        for index, node in enumerate(seed.sphere_walk):
            seed_index.setdefault(node, []).append((seed.mate, index))
    for read_index, node in enumerate(read.sphere_walk):
        for side, seed_position in seed_index.get(node, ()):
            key = (side, seed_position - read_index)
            grouped.setdefault(key, set()).add((read_index, seed_position))
    return tuple(SeedRelativePlacement(read.molecule_id, read.observation_id, read.mate,
                 side, start, tuple(sorted(anchors)))
                 for (side, start), anchors in sorted(grouped.items()))


def build_fragment_neighborhood(seed: PairObservation, observed_pairs=(),
                                config: NeighborhoodConfig | None = None):
    """Register seed-internal regions and raw partially anchored pathlets.

    All canonical physical molecules own exactly one evidence response channel.
    Recruitment currently anchors to either original seed read, not recursively
    to new regions; it does not require the full seed sequence in a recruited read.
    """
    config = config or NeighborhoodConfig()
    pairs = _canonical((seed, *observed_pairs), config.read_config())
    seed_reads = _reads(seed, config.read_config())
    reads = tuple(read for pair in pairs for read in _reads(pair, config.read_config()))
    skeleton = FragmentSkeleton(seed.pair_id, *seed_reads,
        SymbolicBridge(seed_reads[0].sphere_walk[-1], seed_reads[1].sphere_walk[0]))
    placements, residuals = [], []
    region_set, relations, pathlets, layouts = set(), set(), [], []

    def resource(stage, required):
        # No graph/layout prefix masquerades as a complete answer.
        return NeighborhoodProblem(skeleton, config, pairs, reads, (), (), (), (), (),
            tuple(residuals), "resource_unresolved", stage, required)

    for read in reads:
        if read.molecule_id == seed.pair_id:
            candidates = (SeedRelativePlacement(read.molecule_id, read.observation_id,
                read.mate, read.mate, 0,
                tuple((i, i) for i in range(len(read.sphere_walk)))),)
        else:
            candidates = _placements(read, seed_reads)
        if not candidates:
            residuals.append(Residual(read.molecule_id, read.observation_id, "no_seed_kmer_anchor"))
        if len(placements) + len(candidates) > config.max_placements:
            return resource("placements", len(placements) + len(candidates))
        placements.extend(candidates)
        for placement in candidates:
            seed_read = next(s for s in seed_reads if s.mate == placement.seed_mate)
            lower, upper = -config.radius, len(seed_read.sphere_walk) - 1 + config.radius
            projected = tuple(RegionId(placement.seed_mate, placement.start + i, node)
                              for i, node in enumerate(read.sphere_walk))
            inside = tuple(r for r in projected if lower <= r.offset <= upper)
            region_set.update(inside)
            if len(region_set) > config.max_regions:
                return resource("regions", len(region_set))
            if len(inside) < len(projected):
                residuals.append(Residual(read.molecule_id, read.observation_id,
                    "outside_seed_relative_radius", placement))
            if len(set(read.sphere_walk)) != len(read.sphere_walk):
                residuals.append(Residual(read.molecule_id, read.observation_id,
                    "repeat_or_cycle_origin_unresolved", placement))
            pathlets.append(ObservedPathlet(read.observation_id, placement, inside))
            for i, (left, right) in enumerate(zip(projected, projected[1:])):
                if left in region_set and right in region_set and lower <= left.offset <= upper and lower <= right.offset <= upper:
                    relations.add(ObservedRelation(left, right.node, "outgoing", read.observation_id,
                        read.molecule_id, placement, i))
                    relations.add(ObservedRelation(right, left.node, "incoming", read.observation_id,
                        read.molecule_id, placement, i + 1))

    for pair in pairs:
        first = tuple(p for p in placements if p.molecule_id == pair.pair_id and p.mate == "R1")
        second = tuple(p for p in placements if p.molecule_id == pair.pair_id and p.mate == "R2")
        required = max(1, len(first)) * max(1, len(second))
        if len(layouts) + required > config.max_joint_layouts:
            return resource("joint_layouts", len(layouts) + required)
        for left, right in itertools.product(first or (None,), second or (None,)):
            distance = None
            if left and right and left.seed_mate == right.seed_mate:
                distance = right.start + len(pair.r2) - left.start
            layouts.append(JointLayout(pair.pair_id, left, right,
                "conditional_same_seed_frame" if distance is not None else "symbolic_unresolved",
                distance, _soft_insert(distance, config) if distance is not None else 0.0))
    regions = tuple(NeighborRegion(r, implicit_neighbors(r.node), implicit_neighbors(r.node, "incoming")) for r in sorted(region_set))
    return NeighborhoodProblem(skeleton, config, pairs, reads, regions, tuple(placements),
        tuple(sorted(relations)), tuple(pathlets), tuple(layouts), tuple(residuals),
        "bounded_complete" if not residuals else "bounded_with_residuals")


def refine_fragment_neighborhood(problem: NeighborhoodProblem, new_observations):
    """Deterministic rebuild grows observed regions and preserves old raw facts."""
    seed = next(pair for pair in problem.observations if pair.pair_id == problem.skeleton.molecule_id)
    return build_fragment_neighborhood(seed, (*problem.observations, *new_observations), problem.config)


def _base_weight(base, expected, quality, index, config):
    if base == expected:
        return 0.0
    phred = ord(quality[index]) - 33 if quality else config.fallback_phred
    error = min(0.75, 10 ** (-phred / 10))
    return math.log((error / 3) / (1 - error))


def _layout_opinion(layout, selected, read_index, config, frame_bounds):
    covered, weights, atom_emissions, atom_expected = [], {}, {}, {}
    outside = []
    for query, neighbor in selected:
        region = query.region
        lower, upper = frame_bounds[region.seed_mate]
        target_offset = region.offset + (1 if query.direction == "outgoing" else -1)
        if not lower <= target_offset <= upper:
            outside.append(query)
            continue
        channel_weights, emissions = [], []
        for placement in (layout.first, layout.second):
            if placement is None or placement.seed_mate != region.seed_mate:
                continue
            read = read_index[placement.observation_id]
            i = region.offset - placement.start
            observed_step = (0 <= i < len(read.sphere_walk) - 1 if query.direction == "outgoing"
                             else 0 < i < len(read.sphere_walk))
            if observed_step and read.sphere_walk[i] == region.node:
                base_index = i + config.k if query.direction == "outgoing" else i - 1
                expected_base = neighbor[-1] if query.direction == "outgoing" else neighbor[0]
                weight = _base_weight(read.sequence[base_index], expected_base,
                    read.quality, base_index, config)
                channel_weights.append(weight)
                emissions.append(BaseEmission(read.observation_id, base_index,
                    read.sequence[base_index], ord(read.quality[base_index]) - 33
                    if read.quality else config.fallback_phred, weight))
        if channel_weights:
            covered.append(query)
            # Two sequenced ends are still one molecular relation observation.
            base_coordinate = region.offset + config.k if query.direction == "outgoing" else region.offset - 1
            key = (region.seed_mate, base_coordinate)
            weight = max(channel_weights)
            # Querying the same molecular base through multiple local relations
            # does not create additional evidence channels.
            weights[key] = max(weights.get(key, -math.inf), weight)
            atom_emissions.setdefault(key, set()).update(emissions)
            atom_expected[key] = neighbor[-1] if query.direction == "outgoing" else neighbor[0]
    atoms = tuple(MolecularBaseAtom(side, coord, atom_expected[side, coord],
                  tuple(sorted(atom_emissions[side, coord])), weight)
                  for (side, coord), weight in sorted(weights.items()))
    if len(covered) == len(selected):
        return LayoutOpinion(layout, tuple(covered), "joint_covered",
                             math.fsum(weights.values()) + layout.geometry_log_weight, atoms, tuple(outside))
    return LayoutOpinion(layout, tuple(covered), "partial" if covered else "neutral", None, atoms, tuple(outside))


def _logical_reason(selected):
    assigned = {}
    for query, target in selected:
        region = query.region
        neighbor_offset = region.offset + (1 if query.direction == "outgoing" else -1)
        for start, node in ((region.offset, region.node), (neighbor_offset, target)):
            for i, base in enumerate(node):
                coordinate = (region.seed_mate, start + i)
                if coordinate in assigned and assigned[coordinate] != base:
                    return "overlapping_conditional_base_assignments_disagree"
                assigned[coordinate] = base
    return None


def evaluate_neighbor_combinations(problem: NeighborhoodProblem, queries):
    """Joint max/OR over molecular layouts, never sum marginal winners.

    Returned 4**N possibilities retain logically incompatible combinations with
    explicit conditional reasons, not as biological negatives. Response classes
    group current response vectors while members retain distinct future targets.
    """
    requested = tuple(sorted(q if isinstance(q, NeighborQuery) else NeighborQuery(q) for q in queries))
    if not requested or len(set(requested)) != len(requested):
        raise ValueError("query requires distinct nonempty regions")
    required = 4 ** len(requested)
    evaluation_cost = required * len(problem.joint_layouts)
    if problem.status == "resource_unresolved":
        return NeighborEvaluation(requested, (), (), "resource_unresolved", required,
                                  required_evaluations=evaluation_cost)
    known = {r.region_id: r for r in problem.regions}
    if any(q.region not in known for q in requested):
        raise ValueError("query region is outside this observed conditional language")
    if required > problem.config.max_combinations or evaluation_cost > problem.config.max_evaluations:
        return NeighborEvaluation(requested, (), (), "resource_unresolved", required,
                                  required_evaluations=evaluation_cost)
    reads = {r.observation_id: r for r in problem.reads}
    frame_bounds = {read.mate: (-problem.config.radius,
        len(read.sphere_walk) - 1 + problem.config.radius)
        for read in (problem.skeleton.first_read, problem.skeleton.second_read)}
    combinations = []
    for successors in itertools.product(*(implicit_neighbors(q.region.node, q.direction) for q in requested)):
        selected = tuple(zip(requested, successors))
        reason = _logical_reason(selected)
        if reason:
            combinations.append(NeighborCombination(successors, "conditional_logical_incompatible", (), reason))
            continue
        responses = []
        for pair in problem.observations:
            opinions = tuple(_layout_opinion(layout, selected, reads, problem.config, frame_bounds)
                for layout in problem.joint_layouts if layout.molecule_id == pair.pair_id)
            eligible = [o for o in opinions if o.applicability == "joint_covered"]
            if eligible:
                weight = max(o.log_weight for o in eligible)
                applicability = "ambiguous_scope" if len(eligible) < len(opinions) else "conditional_assessed"
            else:
                weight = 0.0
                applicability = "partial" if any(o.covered_queries for o in opinions) else "neutral"
            responses.append(NeighborMoleculeResponse(pair.pair_id, weight, applicability, opinions))
        combinations.append(NeighborCombination(successors, "conditional_compatible", tuple(responses)))
    grouped = {}
    for combo in combinations:
        if combo.status != "conditional_compatible":
            continue
        signature = tuple((r.molecule_id, r.applicability, r.log_weight) for r in combo.responses)
        grouped.setdefault(signature, []).append(combo.successors)
    classes = tuple(NeighborResponseClass(tuple(members), signature)
                    for signature, members in sorted(grouped.items()))
    preferred = []
    compatible = [c for c in combinations if c.status == "conditional_compatible"]
    all_choices = {c.successors for c in compatible}
    if compatible:
        for i, pair in enumerate(problem.observations):
            rows = [(c.successors, c.responses[i]) for c in compatible]
            assessed = [(s, r) for s, r in rows if r.applicability in ("conditional_assessed", "ambiguous_scope")]
            if not assessed:
                continue
            maximum = max(r.log_weight for _, r in assessed)
            winners = {s for s, r in assessed if r.log_weight == maximum}
            if winners != all_choices:
                preferred.append((pair.pair_id, winners))
    conflict = bool(preferred) and not set.intersection(*(s for _, s in preferred))
    status = "conflicting_conditional_evidence_unresolved" if conflict else "bounded_complete"
    if not compatible:
        status = "conditional_logical_unresolved"
    return NeighborEvaluation(requested, tuple(combinations), classes, status, required,
        tuple(p for p, _ in preferred) if conflict else (), evaluation_cost)


def evaluate_neighbors(problem: NeighborhoodProblem, region_id: RegionId, direction="outgoing"):
    return evaluate_neighbor_combinations(problem, (NeighborQuery(region_id, direction),))
