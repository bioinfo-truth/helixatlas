"""Bounded exact, seed-rooted paired-fragment recruitment with auditable witnesses."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from itertools import product

from helixatlas_path.fragment_local import FragmentLocalConfig, _canonical, _reads
from scripts.dynamic_local_deconvolution import Molecule, Placement, agrees


@dataclass(frozen=True)
class GrowthConfig:
    overlap: int = 14
    minimum_insert: int = 70
    maximum_insert: int = 250
    allowed_inserts: tuple[int, ...] = ()
    minimum_start: int = -200
    maximum_start: int = 300
    maximum_hops: int = 8
    budget: int = 100_000
    share_positioned_starts: bool = False
    factor_proof_families: bool = False
    branch_on_observed_sites: bool = False
    factor_registered_proofs: bool = False


@dataclass(frozen=True, order=True)
class Layout:
    molecule: str
    starts: tuple[int, int]


@dataclass(frozen=True, order=True)
class Anchor:
    parent: Layout | None
    mate: int
    start: int
    overlap: tuple[int, int]


@dataclass(frozen=True, order=True)
class Proof:
    depth: int
    layout_choices: tuple[Layout, ...]
    anchors: tuple[Anchor, Anchor]
    parents: tuple[tuple[Layout, tuple[Layout, ...]], ...]


@dataclass(frozen=True)
class Growth:
    status: str
    molecules: dict[str, Molecule]
    proofs: dict[Layout, tuple[Proof, ...]]
    partial: dict[str, tuple[tuple[int, int], ...]]
    observations: tuple
    operations: int
    bridge: None = None


class BudgetExhausted(Exception):
    pass


def grow(seed, observations, config=GrowthConfig()):
    """Recover exact local placements. Each certificate chooses each parent once."""
    if (config.overlap < 1 or config.maximum_hops < 1 or config.budget < 1
            or config.minimum_start > config.maximum_start
            or not 1 <= config.minimum_insert <= config.maximum_insert):
        raise ValueError("invalid growth configuration")
    read_config = FragmentLocalConfig(k=1)
    canonical = _canonical((seed, *observations), read_config)
    population = {pair.pair_id: tuple(read.sequence for read in _reads(pair, read_config))
                  for pair in canonical if pair.pair_id != seed.pair_id}
    root = tuple(read.sequence for read in _reads(seed, read_config))
    index = defaultdict(list)
    matches = defaultdict(lambda: defaultdict(set))
    proofs = defaultdict(set)
    symbolic = defaultdict(set)
    operations = 0

    def count():
        nonlocal operations
        if operations == config.budget:
            raise BudgetExhausted
        operations += 1

    for name, reads in sorted(population.items()):
        for mate, sequence in enumerate(reads):
            for index_offset in range(len(sequence) - config.overlap + 1):
                index[sequence[index_offset:index_offset + config.overlap]].append((name, mate, index_offset))

    def anchors(parent, strands, frame="R1"):
        proposed = set()
        for mate, position, raw in strands:
            for offset in range(len(raw) - config.overlap + 1):
                for name, child_mate, child_offset in index.get(raw[offset:offset + config.overlap], ()):
                    count()
                    start = position + offset - child_offset
                    if config.minimum_start <= start <= config.maximum_start and (
                        parent is None or parent.molecule != name
                    ):
                        proposed.add((name, child_mate, start, mate, position, raw))
        for name, child_mate, start, mate, position, parent_read in sorted(proposed):
            candidate = population[name][child_mate]
            if not agrees(parent_read, candidate, start - position, config.overlap):
                continue
            if frame == "R2":
                symbolic[name].add((f"R{child_mate + 1}", start))
                continue
            if not agrees(root[0], candidate, start, 0):
                continue
            if parent is not None and not all(
                agrees(other, candidate, start - origin, 0)
                for origin, other in zip(parent.starts, population[parent.molecule], strict=True)
            ):
                continue
            overlap = (max(start, position), min(start + len(candidate), position + len(parent_read)))
            matches[name][child_mate, start].add(Anchor(parent, mate, start, overlap))

    def parents_for(anchor, available):
        return available.get(anchor.parent, ()) if anchor.parent is not None else (None,)

    def compatible_with_parent(name, child_starts, anchor):
        if anchor.parent is None:
            return True
        return all(
            agrees(parent_read, read, child_start - parent_start, 0)
            for read, child_start in zip(population[name], child_starts, strict=True)
            for parent_read, parent_start in zip(
                population[anchor.parent.molecule], anchor.parent.starts, strict=True
            )
        )

    def joined_choices(name, left, right):
        chosen = {}
        for proof in (left, right):
            if proof is None:
                continue
            for layout in proof.layout_choices:
                if layout.molecule == name or chosen.setdefault(layout.molecule, layout) != layout:
                    return None
        return chosen

    def output(status):
        if status == "resource_unresolved":
            return Growth(status, {}, {}, {}, canonical, operations)
        by_molecule = defaultdict(list)
        for layout in sorted(proofs):
            left, right = layout.starts
            first_read, second_read = population[layout.molecule]
            actual = dict(enumerate(first_read, left)) | dict(enumerate(second_read, right))
            by_molecule[layout.molecule].append(
                Placement(layout.starts, right + len(second_read) - left, tuple(sorted(actual.items())))
            )
        return Growth(
            status,
            {name: Molecule(tuple(by_molecule[name]), (tuple(sorted(symbolic[name])),) if symbolic[name] else ())
             for name in population},
            {layout: tuple(sorted(choices, key=proof_key)) for layout, choices in sorted(proofs.items())},
            {name: tuple(sorted(matches[name])) for name in population},
            canonical, operations,
        )

    def proof_key(proof):
        anchors_key = tuple((a.parent or Layout("", (0, 0)), a.mate, a.start, a.overlap) for a in proof.anchors)
        return proof.depth, proof.layout_choices, anchors_key, proof.parents

    try:
        anchors(None, ((0, 0, root[0]),))
        anchors(None, ((1, 0, root[1]),), frame="R2")
        for depth in range(1, config.maximum_hops + 2):
            previously_proved = {layout: tuple(sorted(choices, key=proof_key)) for layout, choices in proofs.items()}
            additions = defaultdict(set)
            for name, reads in population.items():
                spans = matches[name]
                lefts = sorted(start for mate, start in spans if mate == 0)
                rights = sorted(start for mate, start in spans if mate == 1)
                for left, right in product(lefts, rights):
                    count()
                    distance = right + len(reads[1]) - left
                    if (left > right or not config.minimum_insert <= distance <= config.maximum_insert
                            or config.allowed_inserts and distance not in config.allowed_inserts
                            or not agrees(*reads, right - left, 0)):
                        continue
                    layout = Layout(name, (left, right))
                    for a, b in product(spans[0, left], spans[1, right]):
                        count()
                        if not all(compatible_with_parent(name, layout.starts, side) for side in (a, b)):
                            continue
                        for x, y in product(parents_for(a, previously_proved), parents_for(b, previously_proved)):
                            count()
                            if 1 + max((p.depth for p in (x, y) if p is not None), default=0) != depth:
                                continue
                            chosen = joined_choices(name, x, y)
                            if chosen is None:
                                continue
                            chosen[name] = layout
                            required = frozenset(chosen.values())
                            if any(frozenset(existing.layout_choices) <= required
                                   for existing in previously_proved.get(layout, ())):
                                continue
                            parents = tuple(sorted({
                                (side.parent, parent.layout_choices)
                                for side, parent in ((a, x), (b, y)) if parent is not None
                            }))
                            additions[layout].add(Proof(depth, tuple(sorted(chosen.values())), (a, b), parents))
            if not additions:
                return output("bounded_complete")
            if depth > config.maximum_hops:
                return output("resource_unresolved")
            for layout, alternatives in sorted(additions.items()):
                by_choices = [(proof, frozenset(proof.layout_choices)) for proof in alternatives]
                alternatives = {proof for proof, chosen in by_choices
                                if not any(other < chosen for _, other in by_choices)}
                if layout not in proofs:
                    strands = tuple((mate, pos, reads) for mate, (pos, reads) in
                                    enumerate(zip(layout.starts, population[layout.molecule], strict=True)))
                    anchors(layout, strands)
                proofs[layout].update(alternatives)
    except BudgetExhausted:
        return output("resource_unresolved")
    raise AssertionError("growth must converge or return a resource status")
