"""Keep repeated pathlet occurrences local in seed-relative fragment inference."""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass, replace
from functools import lru_cache
from itertools import product
from time import perf_counter

from helixatlas_path.fragment_local import FragmentLocalConfig, _canonical
from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import Molecule, Placement, agrees, discover
from scripts.factorized_local_deconvolution import Constraint, compact_terms
from scripts.fragment_boundary_solver import solve_boundary
from scripts.fragment_growth_engine import Anchor, Growth, GrowthConfig, Layout, Proof
from scripts.fragment_inference_engine import Inference, LocalExplanation, joint_scenarios
from scripts.fragment_occurrence_capacity import OccurrenceCapacity, fit_capacity
from scripts.fragment_proof_family import indexed_parent_sources
from scripts.fragment_proof_join import join_proofs, layer_sources
from scripts.fragment_track_branch import TrackBranches
from scripts.fragment_shared_extension import bit_indices, shared_offsets
from scripts.fragment_seed_geometry import admissible_insert, bridge_is_valid, find_rooted_seed_bridges


@dataclass(frozen=True)
class OccurrenceFit:
    inference: Inference
    owners: dict[str, tuple[str, ...]]
    ambiguous: tuple[str, ...]
    overlap_checks: int
    expanded_layouts: int
    index_seconds: float
    recognize_seconds: float
    solve_seconds: float
    capacity: OccurrenceCapacity | None = None
    capacity_mode: str = "exact"
    resource_stage: str | None = None
    path_state: str = "columns"


class _Limit(Exception):
    pass


def literal_anchor(reference, shifted, offset, minimum, quality=""):
    """Find a literal witness within the overlap at a proposed coordinate."""
    left, right = max(0, offset), min(len(reference), offset + len(shifted))
    matched = 0
    for site in range(left, right):
        equal = reference[site] == shifted[site - offset] and (not quality or quality[site] >= "5")
        matched = matched + 1 if equal else 0
        if matched == minimum:
            return site - minimum + 1, site + 1
    return None


def solve_supported(growth, ambiguous, scenario_budget, boundary_budget, *, path_state="columns",
                    boundary_solver=solve_boundary):
    if growth.status != "bounded_complete":
        return Inference(growth.status, growth)
    if not growth.proofs:
        return Inference("no_local_evidence", growth)
    stable = {
        name: Layout(name, row.local[0].starts)
        for name, row in growth.molecules.items()
        if name not in ambiguous and len(row.local) == 1 and any(
            all(layout.molecule not in ambiguous for layout in proof.layout_choices)
            for proof in growth.proofs[Layout(name, row.local[0].starts)]
        )
    }
    reduced = replace(
        growth,
        molecules={name: row for name, row in growth.molecules.items() if name not in stable},
        proofs={layout: tuple(replace(proof, layout_choices=tuple(
            requirement for requirement in proof.layout_choices if requirement.molecule not in stable
        )) for proof in options) for layout, options in growth.proofs.items() if layout.molecule not in stable},
    )
    scenarios = joint_scenarios(reduced, scenario_budget)
    if scenarios is None:
        return Inference("resource_unresolved", growth)
    if not scenarios:
        return Inference("joint_placement_unresolved", growth)

    shape = discover(growth.molecules)
    domains = dict(shape.sites)
    projected = {Layout(name, placement.starts): compact_terms(Molecule((placement,), ()), domains)
                 for name, row in growth.molecules.items() for placement in row.local}
    stable_terms = defaultdict(list)
    for layout in stable.values():
        stable_terms[projected[layout]].append(layout.molecule)
    explanations, fitted = [], {}
    for scenario in scenarios:
        terms = defaultdict(list, {term: names.copy() for term, names in stable_terms.items()})
        for layout in scenario.layouts:
            terms[projected[layout]].append(layout.molecule)
        key = tuple(sorted(terms))
        if key not in fitted:
            fitted[key] = boundary_solver(shape, tuple(Constraint(term, ()) for term in key),
                                          budget=boundary_budget, state_mode=path_state)
        fit, status = fitted[key]
        if status == "resource_unresolved":
            return Inference(status, growth)
        if fit is not None:
            ownership = tuple(Constraint(term, tuple(sorted(terms[term]))) for term in key)
            complete = replace(scenario, layouts=tuple(sorted((*stable.values(), *scenario.layouts))))
            explanations.append(LocalExplanation(complete, ownership, fit))
    if not explanations:
        return Inference("local_universe_conflict", growth)
    return Inference("bounded_complete", growth, tuple(explanations),
                     min(row.fit.minimum_paths for row in explanations))


def infer_occurrences(seed, fragments, config=GrowthConfig(), scenario_budget=40_000, boundary_budget=200_000,
                      *, compress_allocations=False, recognition_only=False, seed_mate_offset=None,
                      seed_bridge=None, seed_is_observation=False, path_state="columns", on_paired_frontier=None,
                      collapse_exact_runs=False, registered_context=None):
    """Explore a conservative occurrence graph, then certify complete layouts."""
    if seed_bridge is not None:
        if seed_mate_offset is not None:
            raise ValueError("supply either a literal seed offset or a bridging certificate")
        fragments = tuple(fragments)
        witnesses = [row for row in fragments if row.pair_id == seed_bridge.molecule]
        if not witnesses or not bridge_is_valid(seed, seed_bridge, witnesses[0], config):
            raise ValueError("seed bridge could not be verified from the paired observations")
        seed_mate_offset = seed_bridge.offset
    elif seed_mate_offset is not None:
        right = reverse_complement(seed.r2)
        offsets = [start for start in range(max(0, config.minimum_insert - len(right)),
                                           min(len(seed.r1) - config.overlap,
                                               config.maximum_insert - len(right)) + 1)
                   if (not config.allowed_inserts or start + len(right) in config.allowed_inserts)
                   and agrees(seed.r1, right, start, config.overlap)]
        if type(seed_mate_offset) is not int or offsets != [seed_mate_offset]:
            raise ValueError("seed mate requires a unique exact overlap within the insert bounds")
    if seed_is_observation and seed_mate_offset is None:
        raise ValueError("a full seed observation requires certified paired coordinates")
    if on_paired_frontier is not None and not seed_is_observation:
        raise ValueError("paired frontier observation requires a full seed observation")
    return _fit_occurrences(seed, fragments, config, scenario_budget, boundary_budget,
                            compress_allocations, recognition_only, seed_mate_offset, seed_is_observation, path_state,
                            on_paired_frontier, collapse_exact_runs, registered_context)


def infer_rooted_seed_frames(seed, fragments, config, *, alternative_budget=8, seed_is_observation=False,
                             path_state="columns"):
    """Evaluate conditional seed frames only after replayable R1-rooted evidence."""
    fragments = tuple(fragments)
    rooted = infer_occurrences(seed, fragments, config, recognition_only=True, compress_allocations=True)
    if rooted.inference.growth.status != "bounded_complete":
        return rooted.inference.growth.status, {}, {}
    bridges = find_rooted_seed_bridges(seed, rooted.inference.growth, config)
    if len(bridges) > alternative_budget:
        return "seed_frame_budget", bridges, {}
    fits = {offset: _fit_occurrences(seed, fragments, config, 40_000, 200_000, True, False, offset,
                                    seed_is_observation, path_state)
            for offset in bridges}
    return "witnessed_seed_frames" if bridges else "seed_frame_unresolved", bridges, fits


def _fit_occurrences(seed, fragments, config, scenario_budget, boundary_budget,
                     compress_allocations, recognition_only, seed_mate_offset, seed_is_observation, path_state,
                     on_paired_frontier=None, collapse_exact_runs=False, registered_context=None):
    if path_state not in ("columns", "constraints"):
        raise ValueError("unknown boundary state mode")
    if registered_context is not None:
        if not recognition_only:
            raise ValueError("registered proof families currently serve recognition only")
        exact = _infer_occurrences(seed, tuple(fragments), config, scenario_budget, boundary_budget,
            compact=False, recognition_only=True, seed_mate_offset=seed_mate_offset,
            seed_is_observation=seed_is_observation, path_state=path_state,
            on_paired_frontier=on_paired_frontier, collapse_exact_runs=collapse_exact_runs,
            registered_context=registered_context)
        return replace(exact, path_state=path_state)
    if compress_allocations:
        fragments = tuple(fragments)
        compact = _infer_occurrences(seed, fragments, config, scenario_budget, boundary_budget,
                                     compact=True, recognition_only=recognition_only, seed_mate_offset=seed_mate_offset,
                                     seed_is_observation=seed_is_observation, path_state=path_state,
                                     on_paired_frontier=on_paired_frontier, collapse_exact_runs=collapse_exact_runs)
        if compact is not None:
            return replace(compact, path_state=path_state)
    exact = _infer_occurrences(seed, fragments, config, scenario_budget, boundary_budget,
                               compact=False, recognition_only=recognition_only, seed_mate_offset=seed_mate_offset,
                               seed_is_observation=seed_is_observation, path_state=path_state,
                               on_paired_frontier=on_paired_frontier, collapse_exact_runs=collapse_exact_runs)
    return replace(exact, path_state=path_state,
                   capacity_mode="exact_fallback" if compress_allocations else exact.capacity_mode)


def _infer_occurrences(seed, fragments, config, scenario_budget, boundary_budget, *, compact, recognition_only,
                       seed_mate_offset, seed_is_observation, path_state, on_paired_frontier, collapse_exact_runs, registered_context=None):
    if (config.overlap < 1 or config.maximum_hops < 1 or config.budget < 1
            or config.minimum_start > config.maximum_start
            or not 1 <= config.minimum_insert <= config.maximum_insert):
        raise ValueError("invalid growth configuration")
    start_time = perf_counter()
    by_name, grouped = {seed.pair_id: seed}, defaultdict(list)
    for row in fragments:
        if not isinstance(row.pair_id, str) or not row.pair_id:
            raise ValueError("nonempty physical molecule id required")
        if row.pair_id in by_name:
            if by_name[row.pair_id] != row:
                raise ValueError("one molecule id has conflicting read content")
            continue
        by_name[row.pair_id] = row
        grouped[row.r1, row.r2, row.q1, row.q2].append(row.pair_id)
    groups = {members[0]: members for members in sorted(tuple(sorted(names)) for names in grouped.values())}
    read_config = FragmentLocalConfig(k=1)
    validated = _canonical((seed, *(by_name[head] for head in groups)), read_config)
    sequences = {row.pair_id: (row.r1, reverse_complement(row.r2)) for row in validated if row != seed}
    other_root = reverse_complement(seed.r2)
    roots = ((0, seed.r1),) if seed_mate_offset is None else ((0, seed.r1), (seed_mate_offset, other_root))
    root_qualities = (seed.q1, seed.q2[::-1]) if seed_is_observation else ("", "")

    def pathlets(raw):
        return tuple(raw[i:i + config.overlap] for i in range(len(raw) - config.overlap + 1))

    words = {raw: pathlets(raw) for raw in sorted({raw for ends in sequences.values() for raw in ends})}
    postings = defaultdict(list)
    for raw, keys in words.items():
        for offset, word in enumerate(keys):
            postings[word].append((raw, offset))
    previous_bases = defaultdict(lambda: defaultdict(list))
    if collapse_exact_runs:
        for word, entries in postings.items():
            for raw, at in entries:
                previous_bases[word][raw[at-1] if at else None].append((raw, at))
    indexed = perf_counter()

    operations = overlap_checks = expanded = 0
    owners = groups
    ambiguous = set()

    def spend():
        nonlocal operations
        if operations == config.budget:
            raise _Limit
        operations += 1

    @lru_cache(maxsize=None)
    def verify(reference, shifted, offset, minimum):
        nonlocal overlap_checks
        spend()
        overlap_checks += 1
        return agrees(reference, shifted, offset, minimum)

    def bounded(position):
        return config.minimum_start <= position <= config.maximum_start

    @lru_cache(maxsize=None)
    def seed_span(root, raw, offset, quality):
        nonlocal overlap_checks
        if seed_is_observation:
            spend()
            overlap_checks += 1
            return literal_anchor(root, raw, offset, config.overlap, quality)
        if verify(root, raw, offset, config.overlap):
            return max(0, offset), min(len(root), offset + len(raw))
        return None

    offsets = defaultdict(set)
    root_hits, other_hits = defaultdict(dict), defaultdict(set)
    proofs = defaultdict(dict)
    partial = defaultdict(set)

    try:
        stage = "positioned_pathlets"
        # Relax only the paired/root conditions here. Every exact overlap has
        # at least one positioned word, so no rooted placement can be missed.
        queue = deque()
        visited = set()

        def enqueue(site, word, previous):
            key = site, word
            if key not in visited:
                visited.add(key)
                queue.append((site, word, previous))
                return True
            return False

        for mate, (start, raw) in enumerate(roots):
            previous_allowed = False
            for i, word in enumerate(pathlets(raw)):
                q = root_qualities[mate]
                allowed = not q or min(q[i:i + config.overlap]) >= "5"
                if allowed:
                    enqueue(start + i, word, raw[i-1] if previous_allowed else None)
                previous_allowed = allowed
        paired_types = defaultdict(set)
        if seed_is_observation:
            for ends in sequences.values():
                for raw in ends:
                    paired_types[raw].add(ends)
        activated = set()
        placed_queue = deque()
        starts_with = defaultdict(list)
        if collapse_exact_runs and seed_is_observation:
            for raw, tokens in words.items():
                if tokens:
                    starts_with[tokens[0]].append(raw)

        @lru_cache(maxsize=None)
        def whole_overlaps(raw):
            # At the left edge of a full overlap the first word of one arm
            # occurs in the other. Checking both orientations of this shift
            # covers containment, proper extensions and repeated occurrences.
            tokens = words[raw]
            if not tokens:
                return ()
            choices = set()
            for target, at in postings[tokens[0]]:
                spend()
                choices.add((target, -at))
            for i, token in enumerate(tokens):
                for target in starts_with.get(token, ()):
                    spend()
                    choices.add((target, i))
            return tuple(sorted((target, delta) for target, delta in choices
                                if verify(raw, target, delta, config.overlap)))

        def publish(raw, position):
            if collapse_exact_runs and seed_is_observation:
                placed_queue.append((raw, position))
                return
            for relative, token in enumerate(words[raw]):
                if enqueue(position + relative, token, raw[relative-1] if relative else None):
                    spend()

        def publish_paired(raw, position):
            # Every complete later proof has two earlier anchors. Waiting for
            # a geometrically possible pair before publishing its pathlets
            # keeps that proof reachable without growing from isolated arms.
            for first, second in sorted(paired_types[raw]):
                candidates = set()
                if raw == first:
                    candidates.update((position, right) for right in offsets[second])
                if raw == second:
                    candidates.update((left, position) for left in offsets[first])
                for left, right in sorted(candidates):
                    spend()
                    if (left > right or not admissible_insert(config, right - left + len(second))
                            or not verify(first, second, right - left, 0)):
                        continue
                    for placement in ((first, left), (second, right)):
                        if placement not in activated:
                            activated.add(placement)
                            publish(*placement)

        # Limit the size of each dense position mask; wider coordinate domains
        # keep their existing sparse representation.
        width = config.maximum_start - config.minimum_start + 1
        share_starts = ((config.share_positioned_starts or registered_context is not None) and collapse_exact_runs and seed_is_observation and width <= 4096
                        and width * len(paired_types) <= 1_000_000)
        while queue:
            coordinate, word, previous = queue.popleft()
            # The preceding registered word yields the identical target shift
            # when the two preceding bases also match. Following predecessors
            # must reach the start of an admitted run, including quality breaks.
            entries = postings[word]
            if collapse_exact_runs and previous is not None:
                entries = (entry for base, bucket in previous_bases[word].items()
                           if base != previous for entry in bucket)
            for raw, relative in entries:
                spend()
                position = coordinate - relative
                if not bounded(position) or position in offsets[raw]:
                    continue
                if not seed_is_observation and not all(verify(root, raw, position - origin, 0) for origin, root in roots):
                    continue
                offsets[raw].add(position)
                if not share_starts:
                    if seed_is_observation:
                        publish_paired(raw, position)
                    else:
                        publish(raw, position)

        # Nonseed certificates require agreement over the whole overlapping
        # arm. Every certified descendant is reachable by induction from the
        # root's permitted literal anchors, on a geometrically possible pair.
        root_positions = offsets
        if share_starts:
            # Every literal seed witness contains a registered high-quality word.
            root_positions = {raw: tuple(starts) for raw, starts in offsets.items()}
            # Every admitted root word has already proposed *all* its literal
            # placements. An arm fully covered by those same positioned words
            # cannot introduce a new destination through an exact overlap.
            root_starts = defaultdict(list)
            for site, word in visited:
                root_starts[word].append(site)

            @lru_cache(maxsize=None)
            def fully_seeded(raw):
                keys = words[raw]
                if not keys:
                    return 0
                return sum(1 << (site - config.minimum_start) for site in root_starts[keys[0]]
                           if bounded(site) and all((site+i, word) in visited for i,word in enumerate(keys)))

            paired_domains = shared_offsets(offsets, paired_types, whole_overlaps, config, verify, spend,
                                            covered=fully_seeded)
        while placed_queue:
            source, origin = placed_queue.popleft()
            for raw, delta in whole_overlaps(source):
                spend()
                position = origin + delta
                if bounded(position) and position not in offsets[raw]:
                    offsets[raw].add(position)
                    publish_paired(raw, position)

        stage = "seed_anchor_checks"
        for raw, positions in root_positions.items():
            for position in positions:
                for mate, (origin, root) in enumerate(roots):
                    span = seed_span(root, raw, position - origin, root_qualities[mate])
                    if span is not None:
                        root_hits[raw][position] = Anchor(None, mate, position, tuple(origin + site for site in span))
                        break
        if seed_mate_offset is None:
            for coordinate, word in enumerate(pathlets(other_root)):
                for raw, relative in postings[word]:
                    spend()
                    position = coordinate - relative
                    if verify(other_root, raw, position, config.overlap):
                        other_hits[raw].add(position)

        stage = "paired_layout_domains"
        domains, symbolic, by_mate = {}, {}, {}
        owners = {}
        multiple_layouts = set()
        for head, ends in sequences.items():
            if share_starts:
                possible = paired_domains[ends]
                multiple = possible.exceeds(1, spend)
            else:
                possible = []
                for left, right in product(*(sorted(offsets[raw]) for raw in ends)):
                    spend()
                    insert = right - left + len(ends[1])
                    if (left <= right and config.minimum_insert <= insert <= config.maximum_insert
                            and (not config.allowed_inserts or insert in config.allowed_inserts)
                            and verify(*ends, right - left, 0)):
                        possible.append((left, right))
                multiple = len(possible) > 1
            alternative_frame = tuple(sorted((f"R{mate+1}", pos) for mate, raw in enumerate(ends)
                                             for pos in other_hits[raw]))
            if compact and alternative_frame:
                return None
            unresolved = multiple or bool(alternative_frame)
            retain = {name: (name,) for name in groups[head]} if unresolved and not compact else {head: groups[head]}
            for name, members in retain.items():
                spend()
                owners[name] = members
                domains[name] = possible if share_starts else tuple(Layout(name, starts) for starts in possible)
                symbolic[name] = (alternative_frame,) if alternative_frame else ()
                by_mate[name] = ends
                if multiple:
                    multiple_layouts.add(name)
                if unresolved:
                    ambiguous.add(name)

        if registered_context is not None and share_starts:
            domains = registered_context.restrict(domains, owners)

        known = defaultdict(lambda: defaultdict(list))

        # A parent endpoint can support only full oriented overlaps. Share that
        # lookup across owners while retaining each parent layout in its bucket.
        reachable = {raw: sum(1 << (pos - config.minimum_start) for pos in root_hits[raw])
                     for raw in words} if share_starts else {}
        tracks = TrackBranches(config.minimum_start, spend) if share_starts and config.branch_on_observed_sites else None
        parents_at = {}
        overlapping_ends = defaultdict(list)

        def index_placement(layout):
            if tracks is not None:
                track_bit = tracks.register(layout, zip(layout.starts, by_mate[layout.molecule], strict=True))
            for mate, (raw, position) in enumerate(zip(by_mate[layout.molecule], layout.starts, strict=True)):
                if share_starts:
                    spend()
                    bucket = parents_at.get((raw, position))
                    if bucket is None:
                        bucket = [] if tracks is None else [0, 0]
                        parents_at[raw, position] = bucket
                        for target, shift in whole_overlaps(raw):
                            spend()
                            target_pos = position + shift
                            if bounded(target_pos):
                                reachable[target] |= 1 << (target_pos - config.minimum_start)
                                overlapping_ends[target, target_pos].append(bucket)
                    if tracks is None:
                        bucket.append((layout, mate))
                    else:
                        bucket[mate] |= track_bit
                    continue
                for offset, word in enumerate(words[raw]):
                    spend()
                    known[position + offset, word][raw[offset-1] if offset else None].append((layout, mate))

        def anchor_options(layout, mate, other_mate=True):
            child = by_mate[layout.molecule]
            raw = child[mate]
            position = layout.starts[mate]
            if position in root_hits[raw]:
                # Root support is weaker than any other certificate at this position.
                yield root_hits[raw][position]
                return
            if share_starts:
                buckets = overlapping_ends.get((raw, position), ())
            else:
                buckets = (bucket for offset, word in enumerate(words[raw])
                           for base, bucket in known.get((position + offset, word), {}).items()
                           if not (collapse_exact_runs and offset and raw[offset-1] == base))
            if tracks is not None:
                # Each contact was registered by whole_overlaps, which already
                # verified the exact anchor span. Route using both paired ends.
                arms = zip(layout.starts, child, strict=True) if other_mate else ((position, raw),)
                candidates = {(parent, pm) for parent, pm in tracks.anchors(buckets, arms)
                              if parent.molecule != layout.molecule
                              and not (compact and other_mate and parent.molecule in ambiguous)}
            else:
                candidates = set()
                for bucket in buckets:
                    for parent, parent_mate in bucket:
                        spend()
                        if parent.molecule == layout.molecule:
                            continue
                        if compact and other_mate and parent.molecule in ambiguous:
                            continue
                        candidates.add((parent, parent_mate))
            for parent, parent_mate in sorted(candidates):
                parent_reads = by_mate[parent.molecule]
                parent_start = parent.starts[parent_mate]
                if tracks is None:
                    if not verify(parent_reads[parent_mate], raw, position - parent_start, config.overlap):
                        continue
                    if not all(
                        verify(p_read, child[c], layout.starts[c] - p_start, 0)
                        for c in ((0, 1) if other_mate else (mate,))
                        for p_read, p_start in zip(parent_reads, parent.starts, strict=True)
                    ):
                        continue
                yield Anchor(parent, parent_mate, position,
                             (max(parent_start, position), min(parent_start + len(parent_reads[parent_mate]),
                                                               position + len(raw))))

        def reachable_layouts():
            # Reads with only one reachable end remain eligible at a later depth.
            # The final partial-anchor pass handles one-ended evidence separately.
            for name, domain in sorted(domains.items()):
                left, right = by_mate[name]
                for starts in domain.starts(reachable[left], reachable[right], spend):
                    layout = Layout(name, starts)
                    if layout not in settled_before:
                        yield layout

        if registered_context is not None and share_starts:
            from scripts.fragment_registered_family import FamilyUnsupported
            stage = "registered_proof_family"
            try:
                grown = registered_context.recognize(domains, owners, by_mate, symbolic, reachable,
                    index_placement, anchor_options, spend, lambda: operations,
                    seed_mate_offset, validated)
            except FamilyUnsupported as error:
                registered_context.audit = dict(registered_context.audit,
                    status="exact_fallback", reason=str(error), spent_before_fallback=operations)
                remaining = config.budget - operations
                if remaining < 1:
                    raise _Limit
                fallback = _infer_occurrences(seed, tuple(r for n, r in by_name.items() if n != seed.pair_id),
                    replace(config, budget=remaining, factor_registered_proofs=False), scenario_budget, boundary_budget,
                    compact=False, recognition_only=recognition_only, seed_mate_offset=seed_mate_offset,
                    seed_is_observation=seed_is_observation, path_state=path_state,
                    on_paired_frontier=on_paired_frontier, collapse_exact_runs=collapse_exact_runs)
                registered_context.audit["fallback_status"] = fallback.inference.status
                growth = replace(fallback.inference.growth, operations=operations+fallback.inference.growth.operations)
                return replace(fallback, inference=replace(fallback.inference, growth=growth))
            return OccurrenceFit(Inference(grown.status, grown), owners, tuple(sorted(ambiguous)),
                overlap_checks, expanded, indexed-start_time, perf_counter()-indexed, 0.0,
                capacity_mode="registered_factored")

        stage = "paired_layout_proofs"
        settled_before = set()
        pending = set() if share_starts else {layout for choices in domains.values() for layout in choices}
        recent = {None: {}}  # The seed anchors are the depth-zero witnesses.
        for depth in range(1, config.maximum_hops + 2):
            if share_starts:
                sources_for_child = layer_sources(proofs, recent, spend)
                parent_index = (indexed_parent_sources(proofs, recent, sources_for_child, spend)
                                if config.factor_proof_families else None)
            added = defaultdict(dict)
            settled = set()
            for layout in reachable_layouts() if share_starts else sorted(pending):
                spend()
                left, right = [list(anchor_options(layout, mate)) for mate in (0, 1)]
                for mate, supports in enumerate((left, right)):
                    if supports:
                        partial[layout.molecule].add((mate, layout.starts[mate]))
                if layout.molecule in multiple_layouts:
                    expanded += 1
                if share_starts:
                    options = join_proofs(layout, depth, ambiguous, left, right, proofs.get(layout, ()),
                                          recent, sources_for_child, spend,
                                          factor_families=config.factor_proof_families, parent_index=parent_index)
                    if options:
                        added[layout] = options
                        base = frozenset((layout,)) if layout.molecule in ambiguous else frozenset()
                        if base in options:
                            settled.add(layout)
                    continue
                for a, b in product(left, right):
                    parents = [tuple(proofs[anchor.parent].values()) if anchor.parent is not None else (None,)
                               for anchor in (a, b)]
                    for p, q in product(*parents):
                        spend()
                        previous = tuple(proof for proof in (p, q) if proof is not None)
                        if 1 + max((proof.depth for proof in previous), default=0) != depth:
                            continue
                        chosen = {layout.molecule: layout}
                        for member in (entry for proof in previous for entry in proof.layout_choices):
                            if member.molecule == layout.molecule or chosen.setdefault(member.molecule, member) != member:
                                break
                        else:
                            dependencies = frozenset(member for member in chosen.values()
                                                     if member.molecule in ambiguous)
                            if any(prior <= dependencies for prior in proofs.get(layout, ())):
                                continue
                            if any(prior <= dependencies for prior in added[layout]):
                                continue
                            added[layout] = {key: value for key, value in added[layout].items() if not dependencies < key}
                            sources = tuple(sorted({(anchor.parent, proof.layout_choices)
                                                    for anchor, proof in ((a, p), (b, q)) if proof is not None}))
                            added[layout][dependencies] = Proof(depth, tuple(sorted(chosen.values())), (a, b), sources)
                            if not dependencies or dependencies == {layout}:
                                settled.add(layout)
            if not any(added.values()):
                break
            if depth > config.maximum_hops:
                raise _Limit
            for layout, options in sorted(added.items()):
                if not proofs[layout]:
                    index_placement(layout)
                proofs[layout].update(options)
            if share_starts:
                settled_before.update(settled)
                recent = added
            else:
                pending.difference_update(settled)
            if on_paired_frontier is not None:
                root = Layout(seed.pair_id, (0, seed_mate_offset))
                frontier = tuple(sorted(layout for layout, options in proofs.items() if options))
                on_paired_frontier(depth, compact, root, frontier,
                                   {layout.molecule: by_name[layout.molecule] for layout in frontier},
                                   {layout.molecule: owners[layout.molecule] for layout in frontier}, operations)

        # Every geometric candidate must be certified without selecting an
        # ambiguous parent. Otherwise use the exact dependency search.
        if compact:
            if share_starts:
                certified = defaultdict(int)
                for layout in proofs:
                    certified[layout.molecule] += 1
                if any(domain.exceeds(certified[name], spend) for name, domain in domains.items()):
                    return None
            elif any(layout not in proofs for choices in domains.values() for layout in choices):
                return None

        # The other mate can be out of scope or absent. Such observations are
        # retained as partial anchors rather than creating a layout.
        stage = "partial_anchors"
        placed_owners = {layout.molecule for layout in proofs}
        partial_owners = set(by_mate) if collapse_exact_runs else set(by_mate) - placed_owners
        for name in sorted(partial_owners):
            for mate, raw in enumerate(by_mate[name]):
                if share_starts:
                    domain = domains[name]
                    mask = domain.left if mate == 0 else domain.right
                    positions = (config.minimum_start + i for i in bit_indices(reachable[raw] & mask))
                else:
                    positions = sorted(offsets[raw])
                for position in positions:
                    if collapse_exact_runs and (mate, position) in partial[name]:
                        continue
                    starts = (position, position)
                    if next(anchor_options(Layout(name, starts), mate, other_mate=False), None) is not None:
                        partial[name].add((mate, position))
    except _Limit:
        if registered_context is not None:
            registered_context.audit = dict(registered_context.audit, status="resource_unresolved",
                resource_stage=stage, operations=operations)
        if compact:
            return None
        grown = Growth("resource_unresolved", {}, {}, {}, validated, operations)
        return OccurrenceFit(Inference(grown.status, grown), owners, tuple(sorted(ambiguous)),
                             overlap_checks, expanded, indexed - start_time, perf_counter() - indexed, 0.0,
                             resource_stage=stage)

    if seed_is_observation and proofs:
        # The verified seed coordinates anchor the problem, and its two raw
        # reads contribute one physical path constraint alongside the neighbors.
        layout = Layout(seed.pair_id, (0, seed_mate_offset))
        root_anchors = tuple(Anchor(None, mate, start, (start, start + len(raw)))
                             for mate, (start, raw) in enumerate(roots))
        proofs[layout][frozenset()] = Proof(0, (layout,), root_anchors, ())
        by_mate[seed.pair_id] = seed.r1, other_root
        owners[seed.pair_id] = (seed.pair_id,)
        symbolic[seed.pair_id] = ()

    placements = defaultdict(list)
    for layout in sorted(proofs):
        left, right = layout.starts
        first, second = by_mate[layout.molecule]
        actual = dict(enumerate(first, left)) | dict(enumerate(second, right))
        placements[layout.molecule].append(
            Placement(layout.starts, right + len(second) - left, tuple(sorted(actual.items())))
        )
    grown = Growth("bounded_complete",
                   {name: Molecule(tuple(placements[name]), symbolic[name]) for name in sorted(owners)},
                   {layout: tuple(options.values()) for layout, options in sorted(proofs.items())},
                   {name: tuple(sorted(partial[name])) for name in sorted(owners)},
                   (seed, *(by_name[name] for name in sorted(owners) if name != seed.pair_id)), operations)
    recognized = perf_counter()
    if recognition_only:
        return OccurrenceFit(Inference(grown.status, grown), owners, tuple(sorted(ambiguous)), overlap_checks,
                             expanded, indexed - start_time, recognized - indexed, 0.0,
                             capacity_mode="compressed" if compact else "exact")
    if compact:
        inference, capacity = fit_capacity(grown, owners, boundary_budget, path_state=path_state)
        return OccurrenceFit(inference, owners, tuple(sorted(ambiguous)), overlap_checks, expanded,
                             indexed - start_time, recognized - indexed, perf_counter() - recognized,
                             capacity, "compressed",
                             resource_stage="local_path_solver" if inference.status == "resource_unresolved" else None)
    inference = solve_supported(grown, ambiguous, scenario_budget, boundary_budget, path_state=path_state)
    return OccurrenceFit(inference, owners, tuple(sorted(ambiguous)), overlap_checks, expanded,
                         indexed - start_time, recognized - indexed, perf_counter() - recognized,
                         resource_stage="local_paths_or_allocations" if inference.status == "resource_unresolved" else None)
