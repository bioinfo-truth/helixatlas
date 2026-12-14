"""Join paired provenance on the ambiguous physical placements it requires."""
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

from scripts.fragment_growth_engine import Anchor, Proof
from scripts.fragment_proof_family import PlacementFamily, bounded_family


@dataclass(frozen=True)
class Witness:
    anchor: Anchor
    proof: Proof | None
    required: frozenset
    latest: bool


def layer_sources(proofs, recent, spend):
    """Reuse each parent's eligible certificates across positions of one child."""
    @lru_cache(maxsize=512)
    def sources(parent, child_name, latest_only):
        if parent is None:
            return ((frozenset(), None),) if not latest_only or None in recent else ()
        pool = recent if latest_only else proofs
        valid = []
        for required, proof in pool.get(parent, {}).items():
            spend()
            if all(member.molecule != child_name for member in proof.layout_choices):
                valid.append((required, proof))
        return tuple(valid)
    return sources


def witness_groups(anchors, sources, child, depth, latest_only, spend):
    """Keep the first witness with each dependency set and depth eligibility."""
    seen, parents = set(), set()
    groups = []
    for anchor in anchors:
        if anchor.parent in parents:
            continue
        parents.add(anchor.parent)
        group = []
        for required, proof in sources(anchor.parent, child.molecule, latest_only):
            spend()
            age = proof.depth if proof else 0
            signature = required, age == depth - 1
            if signature not in seen:
                seen.add(signature)
                group.append(Witness(anchor, proof, *signature))
        if group:
            groups.append(group)
    return groups


class DependencySubsets:
    """Find an already witnessed subset without scanning all stored proofs."""
    def __init__(self):
        self.tree = {}

    def add(self, key):
        node = self.tree
        for member in sorted(key):
            node = node.setdefault(member, {})
        node[None] = key

    def subset(self, key):
        members = sorted(key)

        stack = [(self.tree, 0)]
        while stack:
            node, offset = stack.pop()
            if None in node:
                return node[None]
            for i in range(offset, len(members)):
                child = node.get(members[i])
                if child is not None:
                    stack.append((child, i + 1))
        return None


def join_proofs(child, depth, ambiguous, left, right, prior, recent, sources, spend,
                *, factor_families=False, parent_index=None):
    """Return the same ordered minimal proofs as the scalar anchor/proof products.

    A conflict across valid parent proofs requires two placements of an
    ambiguous owner. Stable owners have one placement. The child's own ID
    is excluded in full (including stable ancestry) before grouping.
    """
    if not left or not right:
        return {}
    new_left = any(a.parent in recent for a in left)
    new_right = any(a.parent in recent for a in right)
    if not (new_left or new_right):
        return {}
    prior_family = None
    if factor_families and bounded_family(prior, 1):
        prior_family = PlacementFamily(prior, spend)
        if parent_index is not None:
            sources = parent_index(child, prior_family)
    left_groups = witness_groups(left, sources, child, depth, not new_right, spend)
    right_groups = witness_groups(right, sources, child, depth, not new_left, spend)
    if not left_groups or not right_groups:
        return {}

    rights = []
    group_masks = []
    by_owner, by_layout = defaultdict(int), defaultdict(int)
    latest = 0
    for group in right_groups:
        group_mask = 0
        for witness in group:
            bit = 1 << len(rights)
            rights.append(witness)
            group_mask |= bit
            if witness.latest:
                latest |= bit
            for member in witness.required:
                by_owner[member.molecule] |= bit
                by_layout[member] |= bit
        group_masks.append(group_mask)
    all_rights = (1 << len(rights)) - 1

    base = frozenset((child,)) if child.molecule in ambiguous else frozenset()
    accepted = {}
    blockers = DependencySubsets()
    family_filters = []
    if prior_family is not None and bounded_family(prior, len(rights)):
        family_filters.append(prior_family.matching_rows(by_layout, all_rights, spend))
    else:
        for key in prior:
            spend()
            blockers.add(key)

    pending_keys = []
    for group in left_groups:
        # Share newly sufficient dependencies across later left anchors too.
        # Smaller batches keep using the incremental subset trie.
        if len(pending_keys) >= 32:
            if len(family_filters) < 8 and bounded_family(pending_keys, len(rights)):
                family = PlacementFamily(pending_keys, spend)
                family_filters.append(family.matching_rows(by_layout, all_rights, spend))
            pending_keys.clear()
        rows = []
        for witness in group:
            spend()
            required = base | witness.required
            if blockers.subset(required) is not None:
                continue
            mask = all_rights if witness.latest else latest
            for covered_rows in family_filters:
                mask &= ~covered_rows(required)
                if not mask:
                    break
            for member in witness.required:
                mask &= ~(by_owner.get(member.molecule, 0) & ~by_layout.get(member, 0))
            if mask:
                rows.append((witness, required, mask))
        # Preserve the scalar order (left anchor, right anchor, left proof,
        # right proof), including which molecular witness wins an exact tie.
        for group_mask in group_masks:
            for i, (witness, required, mask) in enumerate(rows):
                spend()
                options = mask & group_mask
                while options:
                    spend()
                    first = options & -options
                    other = rights[first.bit_length() - 1]
                    key = required | other.required
                    blocker = blockers.subset(key)
                    if blocker is None:
                        parents = (witness, other)
                        members = {child}
                        sources = set()
                        for parent in parents:
                            if parent.proof is not None:
                                choices = parent.proof.layout_choices
                                members.update(choices)
                                sources.add((parent.anchor.parent, choices))
                        proof = Proof(depth, tuple(sorted(members)), (witness.anchor, other.anchor),
                                      tuple(sorted(sources)))
                        accepted[key] = proof
                        if factor_families:
                            pending_keys.append(key)
                        blockers.add(key)
                        if key == base:
                            return {key: proof}
                        blocker = key
                    # Every right witness containing the remaining requirements
                    # will produce this same key or a dominated superset.
                    covered = all_rights
                    for member in blocker - required:
                        covered &= by_layout[member]
                    mask &= ~covered
                    options &= mask
                    rows[i] = witness, required, mask

    # Later proofs can dominate earlier ones at this depth. Previous depths
    # are immutable in the original breadth-first solver.
    minimal = DependencySubsets()
    survivors = set()
    for key in sorted(accepted, key=len):
        spend()
        if minimal.subset(key) is None:
            minimal.add(key)
            survivors.add(key)
    return {key: proof for key, proof in accepted.items() if key in survivors}
