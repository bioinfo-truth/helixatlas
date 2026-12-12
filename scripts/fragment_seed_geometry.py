"""Certify conditional seed geometry with independently observed paired fragments."""

from collections import defaultdict
from dataclasses import dataclass

from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_growth_engine import Layout
from scripts.fragment_shared_atlas import reuse
from scripts.fragment_coordinate_filter import exact_matching_offsets


@dataclass(frozen=True, order=True)
class SeedBridge:
    molecule: str
    starts: tuple[int, int]
    offset: int


@dataclass(frozen=True, order=True)
class RootedSeedBridge:
    molecule: str
    starts: tuple[int, int]
    offset: int
    mate: int
    required_layouts: tuple[Layout, ...]


def admissible_insert(config, insert):
    return reuse('paired_geometry',(config.minimum_insert,config.maximum_insert,tuple(config.allowed_inserts),insert),
                 lambda:(config.minimum_insert <= insert <= config.maximum_insert
                         and (not config.allowed_inserts or insert in config.allowed_inserts)))


def matching_offsets(reference, shifted, overlap):
    """Return every literal alignment having the requested shared span."""
    return exact_matching_offsets(reference, shifted, overlap)


def bridge_sequence(first, second, config):
    right = reverse_complement(second)
    offsets = [position for position in matching_offsets(first, right, config.overlap)
               if position >= 0 and admissible_insert(config, position + len(right))]
    if len(offsets) != 1:
        return None
    offset = offsets[0]
    return offset, first + right[len(first) - offset:]


def bridge_is_valid(seed, bridge, row, config):
    if seed.pair_id == row.pair_id or bridge.molecule != row.pair_id:
        return False
    placed = bridge_sequence(row.r1, row.r2, config)
    if placed is None:
        return False
    offset, observed = placed
    a, b = bridge.starts
    right_seed = reverse_complement(seed.r2)
    return (b == a + offset and type(bridge.offset) is int and bridge.offset >= 0
            and all(config.minimum_start <= start <= config.maximum_start for start in bridge.starts)
            and admissible_insert(config, bridge.offset + len(right_seed))
            and agrees(seed.r1, right_seed, bridge.offset, 0)
            and agrees(seed.r1, observed, a, config.overlap)
            and agrees(right_seed, observed, a - bridge.offset, config.overlap)
            and agrees(seed.r1, row.r1, a, config.overlap)
            and agrees(right_seed, reverse_complement(row.r2), b - bridge.offset, config.overlap))


def bridge_quality_supported(seed, bridge, row, minimum_phred):
    """Check quality on each observed overlap that establishes the coordinate."""
    if not row.q1 or not row.q2:
        return False
    a, b = bridge.starts
    spans = ((a, row.q1, 0, len(seed.r1)), (b, row.q2[::-1], bridge.offset, len(seed.r2)),
             (a, row.q1, b, len(row.r2)), (b, row.q2[::-1], a, len(row.r1)))
    for origin, qualities, other, length in spans:
        left, right = max(0, other - origin), min(len(qualities), other + length - origin)
        if left >= right or any(ord(quality) - 33 < minimum_phred for quality in qualities[left:right]):
            return False
    return True


def find_seed_bridges(seed, observations, config):
    """Group reusable literal wrappings while retaining all physical witnesses."""
    source_groups = defaultdict(set)
    for row in observations:
        if row.pair_id != seed.pair_id:
            source_groups[row.r1, row.r2].add(row.pair_id)
    right_seed = reverse_complement(seed.r2)
    result = defaultdict(set)
    for (first, second), names in sorted(source_groups.items()):
        placed = bridge_sequence(first, second, config)
        if placed is None:
            continue
        offset, observed = placed
        right_hits = tuple(matching_offsets(right_seed, reverse_complement(second), config.overlap))
        for a in matching_offsets(seed.r1, first, config.overlap):
            b = a + offset
            if not (config.minimum_start <= a <= b <= config.maximum_start
                    and agrees(seed.r1, observed, a, 0)):
                continue
            for hit in right_hits:
                translation = b - hit
                if (translation >= 0 and admissible_insert(config, translation + len(right_seed))
                        and agrees(seed.r1, right_seed, translation, 0)
                        and agrees(right_seed, observed, a - translation, 0)):
                    result[translation].update(SeedBridge(name, (a, b), translation) for name in names)
    return {offset: tuple(sorted(bridges)) for offset, bridges in sorted(result.items())}


def find_rooted_seed_bridges(seed, growth, config):
    """Extend an independently certified R1-rooted proof to the symbolic R2."""
    right_seed = reverse_complement(seed.r2)
    reads = {row.pair_id: (row.r1, reverse_complement(row.r2)) for row in growth.observations}
    footprints = {(name, layout.starts): layout.observations for name, molecule in growth.molecules.items()
                  for layout in molecule.local}
    candidates = defaultdict(set)
    for layout, proofs in growth.proofs.items():
        for mate, (start, arm) in enumerate(zip(layout.starts, reads[layout.molecule], strict=True)):
            translations = [start - hit for hit in matching_offsets(right_seed, arm, config.overlap)
                            if start >= hit and admissible_insert(config, start - hit + len(right_seed))
                            and agrees(seed.r1, right_seed, start - hit, 0)]
            if not translations:
                continue
            for proof in proofs:
                observed = {}
                atoms = (atom for dependency in proof.layout_choices
                         for atom in footprints[dependency.molecule, dependency.starts])
                if not all(observed.setdefault(site, base) == base for site, base in atoms):
                    continue
                for offset in translations:
                    if all(observed.get(site, base) == base for site, base in enumerate(right_seed, offset)):
                        candidates[offset].add(RootedSeedBridge(layout.molecule, layout.starts, offset, mate,
                                                                proof.layout_choices))
    return {offset: tuple(sorted(items)) for offset, items in sorted(candidates.items())}
