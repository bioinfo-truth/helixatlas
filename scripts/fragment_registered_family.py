"""Opt-in registered certificate language with a guarded singleton fast path.

The potential graph is an upper bound: it ignores ancestral owner conflicts.
Only if each owner has at most one potential local placement and no symbolic
frame may fixed-placement owners share a rooted AND/OR graph. Direct additional
placements remain alternatives; witness queries cover every such assignment.
The complete physical rule graph and raw evidence remain in the audit result.
"""
from collections import Counter, defaultdict
from dataclasses import asdict
from itertools import product

from scripts.dynamic_local_deconvolution import Molecule, Placement
from scripts.fragment_growth_engine import Anchor, Growth, Layout, Proof
from scripts.fragment_raster import strands
from scripts.fragment_shared_atlas import current_shape_atlas
from scripts.fragment_route_shape import proof_pair_allowed


class FamilyUnsupported(Exception):
    pass


class RegisteredStarts:
    """Exact paired-domain intersection with (left registered OR right registered)."""
    def __init__(self, original, ports):
        self.original = original
        self.left, self.right = original.left, original.right
        self.left_ports = sum(1 << (p-original.origin) for m, p in set(ports) if m == 0 and p >= original.origin)
        self.right_ports = sum(1 << (p-original.origin) for m, p in set(ports) if m == 1 and p >= original.origin)
        self.width = max(original.left.bit_length(), original.right.bit_length(), original.deltas.bit_length(), 1)
        self.reverse_deltas = int(f"{original.deltas:0{self.width}b}"[::-1], 2)
        self.preimages = {}

    def starts(self, left, right, spend):
        yield from self.original.starts(left & self.left_ports, right, spend)
        rights = right & self.right_ports & self.right
        if rights not in self.preimages:
            sources, pending = 0, rights
            while pending:
                spend()
                bit = pending & -pending
                sources |= self.reverse_deltas >> (self.width - bit.bit_length())
                pending ^= bit
            self.preimages[rights] = sources
        yield from self.original.starts(left & ~self.left_ports & self.preimages[rights], rights, spend)

    def exceeds(self, count, spend):
        for _ in self.starts(self.left, self.right, spend):
            count -= 1
            if count < 0:
                return True
        return False


class RegisteredFamily:
    """One invocation's physical scope, route rules, and factored audit language."""
    def __init__(self, seed, config, proposal, observations, registered, reverse, junctions):
        self.seed, self.config = seed, config
        self.proposal, self.observations = proposal, observations
        self.registered, self.reverse, self.junctions = registered, reverse, tuple(junctions)
        self.scope = proposal.get("family_scope")
        self.post_records = proposal.get("family_post_registration", proposal["evidence"])
        self.route_cache = {}
        self.positioned_routes = {}
        self.audit = {"status": "not_started", "scope": "registered_singleton_certificate_language"}

    def allows(self, layout, first, second):
        from scripts.fragment_trunk_links import route_status
        key = layout, first.overlap, second.overlap
        if key not in self.route_cache:
            spans = first.overlap, second.overlap
            atlas = current_shape_atlas()
            if atlas is not None:
                self.route_cache[key] = proof_pair_allowed(self, layout, spans, atlas)
                return self.route_cache[key]
            row = self.observations[layout.molecule]
            ends = (row.r2, row.r1) if self.reverse[layout.molecule] else (row.r1, row.r2)
            exposed = not any(all(j.start <= a and b <= j.start + len(j.core) for a, b in spans) for j in self.junctions)
            route = route_status(zip(layout.starts, strands(ends), strict=True), self.junctions, exposed)
            self.route_cache[key] = route != "shared_only" and not (
                route == "different_route" and (not exposed or max(a for a, _ in spans) < min(b for _, b in spans)))
        return self.route_cache[key]

    def restrict(self, domains, owners):
        return {head: RegisteredStarts(domain, self.registered[head]) for head, domain in domains.items()}

    def _crossing(self, name, starts, direction):
        from scripts.fragment_crossing_context import footprint, identical_runs, open_crossing
        seed_starts = (0, self.proposal["seed_insert"] - len(self.seed.r1))
        root = footprint(self.seed, seed_starts, False)
        template = "".join(root[i][0] for i in range(max(root)+1))
        cores = set()
        for contact in self.proposal["contacts"]:
            core, at = contact["core"], 0
            while (at := template.find(core, at)) >= 0:
                cores.add((at, at+len(core)))
                at += 1
        child = footprint(self.observations[name], starts, direction)
        shared = identical_runs(root, child)
        linked = sorted((a, b) for a, b in cores if any(min(b, hi)-max(a, lo) >= self.config.overlap for lo, hi in shared))
        ports = {n: {(e["reversed"], e["mate"], e["start"]) for e in rec["open_ends"]} for rec in self.post_records for n in rec["ids"]}
        for mate, start in enumerate(starts):
            band = start, start+len(self.observations[name].r1)
            arm = {i: call for i, call in child.items() if band[0] <= i < band[1]}
            missing = None if (direction, mate, start) in ports.get(name, ()) else band
            if open_crossing(root, arm, self.config.overlap, linked, missing):
                return True
        return False

    def _recover(self, graph, allowed, spend):
        """One witness per layout for a conditional assignment, sharing span groups.

        These representatives adapt the legacy Proof API; graph, not this
        selected witness, is the saved complete language of source alternatives.
        """
        chosen = {}
        for depth in range(1, self.config.maximum_hops+1):
            added = {}
            for layout, sides in sorted(graph.items()):
                spend()
                if layout in chosen or layout not in allowed:
                    continue
                groups = []
                for side in sides:
                    by_span = {}
                    for anchor in side:
                        spend()
                        if anchor.parent is None or anchor.parent in chosen:
                            by_span.setdefault(anchor.overlap, anchor)
                    groups.append(tuple(by_span.values()))
                winner = None
                for first in groups[0]:
                    for second in groups[1]:
                        spend()
                        if not self.allows(layout, first, second):
                            continue
                        parents = [(a, chosen.get(a.parent)) for a in (first, second)]
                        actual = 1+max((p.depth for _, p in parents if p is not None), default=0)
                        if actual != depth:
                            continue
                        members, sources = {layout}, set()
                        for anchor, parent in parents:
                            if parent is not None:
                                members.update(parent.layout_choices)
                                sources.add((anchor.parent, parent.layout_choices))
                        winner = Proof(depth, tuple(sorted(members)), (first, second), tuple(sorted(sources)))
                        break
                    if winner is not None:
                        break
                if winner is not None:
                    added[layout] = winner
            chosen.update(added)
            if not added:
                break
        return chosen

    def recognize(self, domains, owners, by_mate, symbolic, reachable, index_placement, anchor_options, spend,
                  operations, seed_mate_offset, validated):
        # Grouped copies can share work only when all conditional ports agree.
        for head, ids in owners.items():
            if any(self.registered[n] != self.registered[head] or self.reverse[n] != self.reverse[head] for n in ids):
                raise FamilyUnsupported("sequence group has different physical registration")
            if len(ids) > 1:
                signatures = {(self.observations[n].r1, self.observations[n].r2,
                               self.observations[n].q1, self.observations[n].q2) for n in ids}
                if len(signatures) != 1:
                    raise FamilyUnsupported("shared physical group has different sequence or quality")
        potential, layers = set(), []
        while True:
            additions = []
            for head, domain in sorted(domains.items()):
                first, second = by_mate[head]
                for starts in domain.starts(reachable[first], reachable[second], spend):
                    spend()
                    layout = Layout(head, starts)
                    if layout in potential:
                        continue
                    sides = [tuple(anchor_options(layout, mate)) for mate in (0, 1)]
                    accepted = False
                    for left in sides[0]:
                        for right in sides[1]:
                            spend()
                            if self.allows(layout, left, right):
                                accepted = True
                                break
                        if accepted:
                            break
                    if accepted:
                        additions.append(layout)
            if not additions:
                break
            for layout in additions:
                potential.add(layout)
                index_placement(layout)
            layers.append({"new": len(additions), "operations": operations()})
        counts = Counter(l.molecule for l in potential)
        if any(n > 1 for n in counts.values()) or any(symbolic[l.molecule] for l in potential):
            self.audit = {"status": "unsupported_multi_placement_or_frame", "potential_layouts": len(potential), "shape_layers": layers}
            raise FamilyUnsupported("potential closure is not singleton per physical owner")
        graph = {layout: tuple(tuple(anchor_options(layout, mate)) for mate in (0, 1)) for layout in sorted(potential)}
        options = defaultdict(set)
        for batch in self.proposal.get("paired_proofs", ()):
            for name in batch["ids"]:
                options[name].add((tuple(batch["starts"]), batch["reversed"]))
        for layout in graph:
            for name in owners[layout.molecule]:
                options[name].add((layout.starts, self.reverse[name]))
        contested = set()
        for name, poses in options.items():
            for starts, direction in poses:
                spend()
                if self._crossing(name, starts, direction):
                    contested.add(name)
        for head, ids in owners.items():
            if len(ids) < 2:
                continue
            if any(options[name] != options[ids[0]] for name in ids):
                raise FamilyUnsupported("physical copies have different direct placement domains")
            if any(len(options[name]) > 1 for name in ids):
                raise FamilyUnsupported("physical copies have independently selectable placement alternatives")
            if len({name in contested for name in ids}) > 1:
                raise FamilyUnsupported("only part of a physical group has an open crossing")
            if self.scope is not None and head in {l.molecule for l in graph}:
                starts = next(l.starts for l in graph if l.molecule == head)
                for kind in ("initial", "proposed"):
                    flags = {(starts, self.reverse[name]) in {
                        (tuple(p), direction) for p, direction in self.scope.get(kind, {}).get(name, ())}
                        for name in ids}
                    if len(flags) > 1:
                        raise FamilyUnsupported("only part of a physical group satisfies extension scope")
        # Enumerate actual direct-vs-recursive placement alternatives only, not
        # exponentially many ancestor chains or independent sequence branches.
        alternatives = {}
        for layout in graph:
            heads = owners[layout.molecule]
            if any(options[name] != options[heads[0]] for name in heads):
                raise FamilyUnsupported("grouped copies have different direct placement alternatives")
            if len(options[heads[0]]) > 1:
                alternatives[layout.molecule] = tuple(sorted(options[heads[0]]))
        states = 1
        for poses in alternatives.values():
            states *= len(poses)
        if states > 40_000:
            raise FamilyUnsupported("conditional direct-placement assignments exceed existing scenario bound")
        proofs = defaultdict(set)
        raw = self._recover(graph, set(graph), spend)
        if set(raw) != set(graph):
            raise FamilyUnsupported("rooted closure requires certificates beyond the hop bound")
        for layout, proof in raw.items():
            proofs[layout].add(proof)
        assignment_audit = []
        names = sorted(alternatives)
        for choices in product(*(alternatives[n] for n in names)):
            assignment = dict(zip(names, choices))
            admitted = set()
            for layout in graph:
                spend()
                ids = owners[layout.molecule]
                if set(ids) & contested:
                    continue
                if layout.molecule in assignment and assignment[layout.molecule] != (layout.starts, self.reverse[layout.molecule]):
                    continue
                if self.scope is not None and not any(
                    (layout.starts, self.reverse[name]) in {(tuple(p), rev) for p, rev in self.scope.get(key, {}).get(name, ())}
                    for name in ids for key in ("initial", "proposed")):
                    continue
                admitted.add(layout)
            recovered = self._recover(graph, admitted, spend)
            for layout, proof in recovered.items():
                proofs[layout].add(proof)
            assignment_audit.append({"assignment": [(n, p, rev) for n, (p, rev) in sorted(assignment.items())],
                                     "rooted_layouts": [(l.molecule, l.starts) for l in sorted(recovered)]})
        molecules = {}
        for head in owners:
            local = []
            for layout in sorted(proofs):
                if layout.molecule != head:
                    continue
                first, second = by_mate[head]
                bases = dict(enumerate(first, layout.starts[0])) | dict(enumerate(second, layout.starts[1]))
                local.append(Placement(layout.starts, layout.starts[1]+len(second)-layout.starts[0], tuple(sorted(bases.items()))))
            molecules[head] = Molecule(tuple(local), symbolic[head])
        self.audit = {"status": "bounded_complete_factored_language", "operations": operations(), "shape_layers": layers,
            "physical_groups": {n: list(ids) for n, ids in owners.items()}, "contested_ids": sorted(contested),
            "conditional_assignments": assignment_audit,
            "rules": [{"owner": l.molecule, "starts": l.starts,
                       "anchors": [[asdict(a) for a in side] for side in sides],
                       "allowed_span_pairs": [[left.overlap, right.overlap]
                           for left in {a.overlap: a for a in sides[0]}.values()
                           for right in {a.overlap: a for a in sides[1]}.values()
                           if self.allows(l, left, right)]} for l, sides in graph.items()],
            "geometry": asdict(self.config),
            "registration": {n: sorted(v) for n, v in self.registered.items()},
            "orientations": dict(self.reverse),
            "junctions": [asdict(j) for j in self.junctions],
            "post_registration": self.post_records,
            "promotion_scope": self.scope,
            "raw_observations": [asdict(self.seed)] + [asdict(self.observations[n]) for n in sorted(self.registered)],
            "representatives_are_unique_proofs": False,
            "semantics": "least rooted AND/OR closure; selected witnesses are API adapters, not unique molecular explanations"}
        return Growth("bounded_complete", molecules, {l: tuple(sorted(v, key=lambda p: (p.depth, p.layout_choices, repr(p.anchors), p.parents))) for l, v in proofs.items()}, {}, validated, operations())
