"""Sample-level finite fragment hypotheses for the #141 synthetic assay."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from heapq import merge
from time import perf_counter

import numpy as np

from helixatlas_path.xt2_m1_prototype import (
    Fragment, PointCloud, PrototypeConfig, SegmentGraph, verify_placements,
)
from scripts.xt2_sample_contract import (
    GAP, INSERT, K, LEFT, MAX_CHECKS, MAX_PLACEMENTS, MAX_REGIONS, MIN_STARTS, READ, RIGHT,
    digest, validate,
)

CONFIG = PrototypeConfig(insert_center=INSERT, insertion_tolerance=0)


class Boundary(Exception):
    """The finite search could not close within a frozen resource limit."""


@dataclass
class Skeleton:
    sequence: str
    pair: tuple[str, str]
    fragments: list[Fragment] = field(default_factory=list)
    core: str | None = None
    start: int | None = None


def skeletons(fragments):
    grouped = {}
    for fragment in fragments:
        first, second = fragment.oriented()
        delta = INSERT - READ
        span = first + second[READ - delta :]
        pair = (first, second)
        grouped.setdefault(pair, Skeleton(span, pair)).fragments.append(fragment)
    for skeleton in grouped.values():
        span = skeleton.sequence
        left = span.find(LEFT)
        right = span.find(RIGHT)
        if (0 <= left and left + len(LEFT) <= right
                and span.find(LEFT, left + 1) < 0 and span.find(RIGHT, right + 1) < 0):
            skeleton.core = span[left : right + len(RIGHT)]
            skeleton.start = -left
    return sorted(grouped.values(), key=lambda group: (group.sequence, group.pair))


def fragments_by_track(graph, groups):
    """Expand each paired seed over its oriented sphere segments, retaining the boundary."""
    signatures = {}
    for group in groups:
        fragment = group.fragments[0]
        segments = sorted(graph.neighbourhood(fragment, CONFIG.extension_segments))
        signatures[group.sequence] = segments
    return signatures


def shape_order(fragments, regions, island_placements):
    """One whole-sample cloud. Per-region priority combines trajectory, density and pair trends."""
    started = perf_counter()
    cloud = PointCloud(fragments, CONFIG)
    embedding_seconds = perf_counter() - started
    started = perf_counter()
    features = {}
    for key, groups in regions.items():
        trajectory = []
        radius = []
        residuals = []
        tangent_changes = []
        if groups[0].start is None:
            positions = island_placements[key]
            ordered_groups = sorted(groups, key=lambda group: positions[group.sequence][0][0])
        else:
            ordered_groups = sorted(groups, key=lambda group: group.start)
        for group in ordered_groups:
            for fragment in group.fragments:
                first, second = cloud.pair(fragment)
                trajectory.append((first + second) / 2)
                neighbourhood = cloud.neighbourhood(first, CONFIG.neighbours)
                radius.append(float(np.linalg.norm(neighbourhood - first, axis=1).mean()))
                trend, _ = cloud.paired_trend(fragment)
                residuals.append(float(np.linalg.norm(second - first - trend)))
                tangent_changes.append(1.0 - abs(float(cloud.tangent(first) @ cloud.tangent(second))))
        steps = np.diff(np.asarray(trajectory), axis=0)
        turning = np.linalg.norm(np.diff(steps, axis=0), axis=1)
        density_change = np.abs(np.diff(radius))
        components = {
            "trajectory": float(np.mean(tangent_changes)) + (float(turning.mean()) if turning.size else 0),
            "density_change": float(density_change.mean()) if density_change.size else 0,
            "paired_vector": float(np.mean(residuals)),
        }
        features[key] = dict(components, priority=sum(components.values()))
    order = sorted(regions, key=lambda key: (-features[key]["priority"], key))
    return order, features, {"embedding_s": embedding_seconds, "morphology_s": perf_counter() - started}


def observed_flow(fragments):
    """Read-internal directed transitions, each molecule counted once per edge."""
    flow = defaultdict(set)
    for fragment in fragments:
        for read in fragment.oriented():
            for offset in range(READ - K):
                flow[read[offset : offset + K + 1]].add(fragment.fragment_id)
    return flow


def opening_regions(groups):
    """Transitive association of fragment skeletons through shared directed k-mers."""
    memberships = defaultdict(set)
    for index, group in enumerate(groups):
        for offset in range(INSERT - K + 1):
            memberships[group.sequence[offset : offset + K]].add(index)
    neighbours = defaultdict(set)
    for indices in memberships.values():
        anchor = min(indices)
        neighbours[anchor].update(indices)
        for index in indices:
            neighbours[index].add(anchor)
    unseen = set(range(len(groups)))
    regions = {}
    while unseen:
        queue = [min(unseen)]
        connected = set()
        while queue:
            index = queue.pop()
            if index in unseen:
                unseen.remove(index)
                connected.add(index)
                queue.extend(neighbours[index] & unseen)
        members = sorted((groups[index] for index in connected), key=lambda group: group.sequence)
        regions[members[0].sequence] = members
    return regions


def indexed_overlaps(end, beginning, side):
    """Look up the directed prefix word at admissible suffix starts."""
    seed = beginning[:K]
    offset = end.find(seed, len(end) - min(len(end), len(beginning)) + 1)
    while offset >= 0:
        yield len(end) - offset, side, end, beginning
        offset = end.find(seed, offset + 1)


def joined_blocks(key, groups, ledger, island):
    """Extend the canonical seed order and charge each tested join."""
    blocks = []
    region = digest(key.encode())
    for group in groups:
        span = group.sequence
        skeleton = digest(span.encode())
        for index, block in enumerate(blocks):
            row = ledger.structural("containment", region=region, skeleton=skeleton, block=index)
            row["matched"] = span in block
            if row["matched"]:
                break
        else:
            matches = []
            for index, block in enumerate(blocks):
                overlaps = merge(indexed_overlaps(block, span, "append"),
                                 indexed_overlaps(span, block, "prepend"),
                                 key=lambda trial: (-trial[0], trial[1]))
                for overlap, side, left, right in overlaps:
                    row = ledger.structural("overlap", region=region, skeleton=skeleton,
                                            block=index, size=overlap, side=side)
                    row["matched"] = left.endswith(right[:overlap])
                    if row["matched"]:
                        matches.append((overlap, index, side))
                        break
            if matches:
                overlap, index, side = max(matches)
                ledger.expand("extend_block", region, skeleton=skeleton, block=index, size=overlap, side=side)
                block = blocks[index]
                blocks[index] = block + span[overlap:] if side == "append" else span + block[overlap:]
            else:
                ledger.expand("seed_block", region, skeleton=skeleton)
                blocks.append(span)
    ledger.expand("island_path", island)
    return ("N" * GAP).join(blocks)


class CheckLedger:
    def __init__(self, report, max_checks, *, reuse_open_witness=False):
        self.report = report
        self.max_checks = min(max_checks, MAX_CHECKS)
        self.reuse_open_witness = reuse_open_witness
        self.island_checks = {}
        self.seconds = 0.0
        self.reused_molecules = 0
        self.track_reuses = 0

    def record(self, collection, **item):
        if sum(len(self.report[key]) for key in ("checks", "structure_checks", "expansions")) >= self.max_checks:
            raise Boundary("verification_limit")
        self.report[collection].append(item)
        return item

    def expand(self, kind, target, **details):
        self.record("expansions", kind=kind, target=target, **details)

    def structural(self, kind, **details):
        return self.record("structure_checks", kind=kind, **details)

    def compare(self, group, path, identity, *, prototype, witness_source=None, **details):
        """Charge the requested raw or exact-coordinate comparison before executing it."""
        row = self.record("checks", skeleton=digest(group.sequence.encode()), path=identity,
                          method="prototype" if prototype else "exact_slice",
                          witness_molecules=[fragment.fragment_id for fragment in group.fragments], **details)
        sequence = path["sequence"]
        origin = path["origin"]
        matches = None
        if witness_source is not None:
            island, track, other, offsets = witness_source
            matches = self.derive_witness(group, row, island, track, other, offsets)
        if matches is not None:
            row["method"] = "island_coordinates"
        elif prototype:
            started = perf_counter()
            matches = verify_placements(sequence, group.fragments[0], (0, len(sequence)), CONFIG,
                                        limit=MAX_PLACEMENTS + 1)
            self.seconds += perf_counter() - started
        else:
            # Each closed skeleton contains both unique markers. Its placement
            # is forced to align the visible left marker and must match entirely.
            first = group.start + origin
            span = sequence[first : first + INSERT]
            matches = [(first, first + INSERT - READ, INSERT)] if span == group.sequence else []
        row["placements"] = [[first - origin, second - origin, insert]
                             for first, second, insert in matches[:MAX_PLACEMENTS]]
        row["overflow"] = len(matches) > MAX_PLACEMENTS
        if row["overflow"]:
            raise Boundary("placements_limit")
        if self.reuse_open_witness and details.get("purpose") == "island_coordinates":
            self.island_checks[row["skeleton"], identity] = (sequence, origin, row)
        self.reused_molecules += len(group.fragments) - 1
        return row["placements"]

    def derive_witness(self, group, row, island, track, other, offsets):
        """Use only a completed scan of this exact island and oriented pair."""
        proof = row["coordinate_reuse"] = {"source_path": island, "anchor_probes": 0}
        cached = self.island_checks.get((row["skeleton"], island))
        first, second = group.pair
        delta = INSERT - READ
        if offsets is None:
            proof["fallback"] = "witness_layout"
        elif (not 0 < K <= READ or not 0 < delta <= READ
              or CONFIG.insert_center != INSERT or CONFIG.insertion_tolerance != 0
              or len(first) != READ or len(second) != READ or set(first + second) - set("ACGT")
              or first != group.fragments[0].r1 or group.fragments[0].oriented() != group.pair
              or first[delta:] != second[: READ - delta] or group.sequence != first + second[READ - delta:]):
            proof["fallback"] = "pair_geometry"
        elif (cached is None or cached[:2] != (track, 0) or not cached[2]["placements"]
              or cached[2]["witness_molecules"] != row["witness_molecules"]):
            proof["fallback"] = "island_scan_unavailable"
        else:
            # Each legal start matches this directed prefix. Its absence in the
            # other island excludes all starts there. The two overlapping reads
            # constrain every base across the insert, so N separates all copies.
            anchor = first[:K]
            proof["anchor_probes"] = 1
            if anchor not in other:
                proof.update(offsets=offsets, anchor=anchor, orientation="FR")
                return [(a + offset, b + offset, insert) for offset in offsets
                        for a, b, insert in cached[2]["placements"]]
            proof["fallback"] = "other_island_anchor"
        return None

    def summarize(self):
        prototype = sum(row["method"] == "prototype" for row in self.report["checks"])
        derived = (sum(row["method"] == "island_coordinates" for row in self.report["checks"])
                   if self.reuse_open_witness else 0)
        pair_slices = len(self.report["checks"]) - prototype - derived
        structural = len(self.report["structure_checks"])
        expansions = len(self.report["expansions"])
        self.report.update(
            candidate_states=expansions + sum(row["kind"] == "overlap" for row in self.report["structure_checks"]),
            verification_count=prototype + pair_slices + structural,
            work={
                "budget_used": prototype + pair_slices + derived + structural + expansions,
                "expanded_objects": expansions,
                "advanced_pair_checks": prototype,
                "prototype_calls": prototype,
                "exact_pair_slices": pair_slices,
                "emitted_pair_placements": sum(len(row["placements"]) + row["overflow"]
                                               for row in self.report["checks"]),
                "light_structure_checks": structural,
                "input_pair_overlap_checks": sum(row["kind"] == "input_overlap"
                                                 for row in self.report["structure_checks"]),
                "reused_molecule_checks": self.reused_molecules,
                "reused_shape_tracks": self.track_reuses,
                "unverified_pair_obligations": sum(row.get("pair_count", int("skeleton" in row))
                                                   for row in self.report["skipped"]),
                "unverified_open_families": sum("family" in row for row in self.report["skipped"]),
            },
        )
        if self.reuse_open_witness:
            proofs = [row["coordinate_reuse"] for row in self.report["checks"] if "coordinate_reuse" in row]
            self.report["work"].update(
                coordinate_derivations=derived,
                witness_scan_fallbacks=sum("fallback" in proof for proof in proofs),
                other_island_anchor_probes=sum(proof["anchor_probes"] for proof in proofs),
            )


def observed_copies(spans):
    """A copy lower bound from jointly spanned occurrences within a physical pair."""
    copies = Counter()
    for span in spans:
        copies |= Counter(span[i : i + K] for i in range(len(span) - K + 1))
    return {word: count for word, count in copies.items() if count > 1}


def closed_path(core, groups):
    """Coordinates relative to the observed left boundary, including library flanks."""
    left_group = min(groups, key=lambda group: group.start)
    right_group = max(groups, key=lambda group: group.start)
    left_flank = left_group.sequence[: -left_group.start]
    end = len(core) - right_group.start
    right_flank = right_group.sequence[end:]
    return {"sequence": left_flank + core + right_flank, "origin": len(left_flank), "observed_core": core,
            "observed_repeat_copies": observed_copies([core])}


def solve_closed(regions, order, ledger, report):
    """Distinct double-bracketed sequences are obligatory in every visible explanation."""
    names = {core: digest(core.encode()) for core in regions}
    for core, name in sorted(names.items()):
        ledger.expand("closed_path", name)
        report["paths"][name] = closed_path(core, regions[core])
    for core in sorted(names, key=names.get):
        name = names[core]
        excluded = sorted(set(names.values()) - {name})
        if excluded:
            members = sorted(digest(group.sequence.encode()) for group in regions[core])
            report["skipped"].append({
                "source_path": name, "skeletons": members, "excluded_paths": excluded,
                "pair_count": len(members) * len(excluded),
                "reason": "distinct_observed_complete_brackets", "possible_label_effect": [],
            })
    qualified = []
    for core in order:
        groups = regions[core]
        name = names[core]
        path = report["paths"][name]
        starts = set()
        for group in groups:
            start = group.start
            second = start + INSERT - READ
            signature = digest(group.sequence.encode())
            advanced = len(starts) < MIN_STARTS and len(qualified) < 2
            placements = ledger.compare(group, path, name, prototype=advanced)
            if placements != [[start, second, INSERT]]:
                raise ValueError("closed path contradicts a paired witness")
            starts.add((start, second))
            report["domains"][signature] = [[name, *placement] for placement in placements]
        report["start_support"][name] = sorted(starts)
        report["bracketed_start_support"][name] = sorted(starts)
        if len(starts) >= MIN_STARTS:
            qualified.append(name)
    ledger.expand("composition", "closed")
    report["hypotheses"] = [sorted(names.values())]
    report["supporting_regions"] = sorted(qualified)
    if len(qualified) >= 2:
        return "multi", "complete_bracket_coverage"
    if len(names) == len(qualified) == 1:
        return "single", "complete_bracket_coverage"
    return "unresolved", "insufficient_distinct_starts"


def prepare_open(regions, ledger, report):
    tracks = {}
    positions = {}
    for key in sorted(regions):
        island = "island_" + digest(key.encode())
        track = joined_blocks(key, regions[key], ledger, island)
        tracks[key] = track
        report["paths"][island] = {
            "sequence": track, "origin": 0,
            "observed_repeat_copies": observed_copies(group.sequence for group in regions[key]),
        }
        positions[key] = {}
        for group in regions[key]:
            placements = ledger.compare(group, report["paths"][island], island, prototype=True,
                                        purpose="island_coordinates")
            if not placements:
                raise ValueError("open island does not cover a paired skeleton")
            positions[key][group.sequence] = placements
    return tracks, positions


def witness_offsets(tracks, witness):
    """Certify that the entire zero-origin witness consists of exact island copies and N gaps."""
    (first, left), (second, right) = tracks.items()
    sequence = witness["sequence"]
    middle = len(left) + GAP
    repeat = middle + len(right) + GAP
    if (witness["origin"] != 0 or not left or not right or GAP <= 0
            or len(sequence) != repeat + len(left)
            or not sequence.startswith(left) or not sequence.startswith(right, middle)
            or not sequence.startswith(left, repeat)
            or sequence[len(left):middle] != "N" * GAP or sequence[middle + len(right):repeat] != "N" * GAP):
        return {}
    return {first: [0, repeat], second: [middle]}


def solve_open(regions, order, tracks, island_placements, ledger, report):
    """Construct both labels over common paths, retaining the unexpanded open family."""
    if len(tracks) != 2:
        return "unresolved", "open_domain_without_two_supported_islands"
    names = {key: "island_" + digest(key.encode()) for key in tracks}
    left, right = tracks.values()
    gap = "N" * GAP
    ledger.expand("open_repeat_path", "one_with_repeat")
    report["paths"]["one_with_repeat"] = {
        "sequence": gap.join((left, right, left)), "origin": 0,
        "observed_repeat_copies": observed_copies(group.sequence for groups in regions.values() for group in groups),
        "hypothetical_copy": {"path": names[min(tracks)], "start": len(left) + len(right) + 2 * GAP},
        "hypothetical_bridges": [[len(left), len(left) + GAP],
                                 [len(left) + GAP + len(right), len(left) + 2 * GAP + len(right)]],
    }
    name = "one_with_repeat"
    witness = report["paths"][name]
    offsets = witness_offsets(tracks, witness) if ledger.reuse_open_witness else {}
    for key in order:
        island = names[key]
        witness_source = None
        if ledger.reuse_open_witness:
            other = next(track for other_key, track in tracks.items() if other_key != key)
            witness_source = (island, tracks[key], other, offsets.get(key))
        starts = set()
        for group in regions[key]:
            signature = digest(group.sequence.encode())
            positions = island_placements[key][group.sequence]
            starts.add(tuple(positions[0][:2]))
            placements = ledger.compare(group, witness, name, prototype=True, witness_source=witness_source)
            if not placements:
                raise ValueError("open witness does not cover a paired skeleton")
            report["domains"][signature] = [[island, *position] for position in positions]
            report["domains"][signature].extend([name, *placement] for placement in placements)
        report["start_support"][island] = sorted(starts)
    if any(len(starts) < MIN_STARTS for starts in report["start_support"].values()):
        return "unresolved", "insufficient_distinct_starts"

    islands = sorted(names.values())
    ledger.expand("composition", "open_single")
    report["hypotheses"].append(["one_with_repeat"])
    ledger.expand("composition", "open_multi")
    report["hypotheses"].append(islands)
    for key in sorted(tracks):
        other = next(name for name in islands if name != names[key])
        for group in regions[key]:
            report["skipped"].append({
                "path": other, "skeleton": digest(group.sequence.encode()),
                "reason": "disjoint_directed_kmer_components", "possible_label_effect": [],
            })
    report["skipped"].append({
        "family": "open_islands", "reason": "two_feasible_labels_are_monotone_under_more_choices",
        "regions": islands, "unexpanded": ["island_orders", "partitions", "extra_copies", "bridge_bases"],
        "requires": sorted([[row["skeleton"], row["path"]] for row in report["checks"]]),
        "labels_retained": ["single", "multi"], "possible_label_effect": [],
    })
    return "unresolved", "both_compositions_feasible"


def predict(payload, arm, *, max_checks=MAX_CHECKS, reuse_open_witness=False):
    started = perf_counter()
    fragments = tuple(Fragment(**row) for row in validate(payload))
    groups = skeletons(fragments)
    graph_boundary = None
    try:
        graph = SegmentGraph.build(fragments, CONFIG, enumerate_paths=False)
    except ValueError as error:
        if "circular structure unsupported" not in str(error):
            raise
        graph = None
        graph_boundary = "sphere_circular_index_boundary"
    local_tracks = fragments_by_track(graph, groups) if graph else {}
    flow = observed_flow(fragments)
    closed = all(group.core is not None for group in groups)
    unmarked = all(LEFT not in group.sequence and RIGHT not in group.sequence for group in groups)
    regions = defaultdict(list)
    if closed:
        for group in groups:
            regions[group.core].append(group)
    elif unmarked:
        regions = opening_regions(groups)
    pairs = defaultdict(set)
    reversals = defaultdict(set)
    for edge in flow:
        pairs[edge[:-1]].add(edge[-1])
        reversals[edge[1:]].add(edge[0])
    index_seconds = perf_counter() - started

    report = {
        "arm": arm, "status": "unresolved", "reason": None, "checks": [], "skipped": [],
        "expansions": [], "structure_checks": [], "region_order": [],
        "possible_label_changing_unprocessed": [], "hypotheses": [], "paths": {}, "domains": {},
        "start_support": {}, "bracketed_start_support": {}, "molecule_count": len(fragments),
        "skeleton_count": len(groups), "assignment_rule": "one placement per molecule in each hypothesis",
        "region_count": len(regions), "candidate_states": 0,
        "sphere": {"segments": len(graph.segments) if graph else 0,
                   "expanded_seed_windows": len(local_tracks),
                   "anchor_read_segment_queries": 2 * len(fragments) * len(graph.segments) if graph else 0,
                   "observed_segments": [
                       {"id": segment.identifier, "sequence": segment.sequence,
                        "molecules": list(segment.fragments)}
                       for segment in graph.segments
                   ] if graph else [],
                   "edges": len(flow), "branch_vertices": sum(len(nodes) > 1 for nodes in pairs.values()),
                   "join_vertices": sum(len(nodes) > 1 for nodes in reversals.values()),
                   "seed_windows": {digest(seq.encode()): track
                                                       for seq, track in local_tracks.items()}},
        "source_ledger": {digest(group.sequence.encode()): [item.fragment_id for item in group.fragments]
                          for group in groups},
        "flow": {edge: sorted(molecules) for edge, molecules in sorted(flow.items())},
    }
    costs = {"index_and_constraints_s": index_seconds, "embedding_s": 0, "morphology_s": 0}
    order = sorted(regions)
    ledger = CheckLedger(report, max_checks, reuse_open_witness=reuse_open_witness)
    started = perf_counter()
    try:
        for group in groups:
            row = ledger.structural("input_overlap", skeleton=digest(group.sequence.encode()))
            first, second = group.pair
            row["matched"] = first[INSERT - READ:] == second[: 2 * READ - INSERT]
            if not row["matched"]:
                raise ValueError("paired overlap conflict at the registered insert")
        if graph_boundary:
            raise Boundary(graph_boundary)
        if len(regions) > MAX_REGIONS:
            raise Boundary("region_limit")
        if any(not window for window in local_tracks.values()):
            raise Boundary("sphere_seed_outside_window")
        tracks, island_placements = ({}, {})
        if unmarked and len(regions) == 2:
            tracks, island_placements = prepare_open(regions, ledger, report)
        if arm == "D" and (closed or tracks):
            order, features, shape_costs = shape_order(fragments, regions, island_placements)
            ledger.track_reuses = len(tracks)
            report["shape"] = {digest(key.encode()): feature for key, feature in features.items()}
            costs.update(shape_costs)
        report["region_order"] = [digest(key.encode()) for key in order]
        if closed:
            status, reason = solve_closed(regions, order, ledger, report)
        elif unmarked:
            status, reason = solve_open(regions, order, tracks, island_placements, ledger, report)
        else:
            status, reason = "unresolved", "partial_or_conflicting_boundary"
        report.update(status=status, reason=reason)
    except Boundary as error:
        report.update(status="resource_unresolved", reason=str(error))
    ledger.summarize()
    report["work"]["pending_pair_obligations"] = 0
    report["composition_states"] = len(report["hypotheses"])
    if report["reason"] not in {"complete_bracket_coverage", "both_compositions_feasible"}:
        pending = []
        if closed or (unmarked and len(regions) == 2):
            for key, members in regions.items():
                name = digest(key.encode())
                paths = (name,) if closed else ("island_" + name, "one_with_repeat")
                pending.extend([digest(group.sequence.encode()), path] for group in members for path in paths)
        finished = {(row["skeleton"], row["path"]) for row in report["checks"] if not row["overflow"]}
        remaining = sorted(item for item in pending if tuple(item) not in finished)
        report["work"]["pending_pair_obligations"] = len(remaining)
        report["possible_label_changing_unprocessed"] = [{
            "scope": "sample_composition", "reason": report["reason"], "effect": ["single", "multi"],
            "remaining_skeletons": sorted(
                set(report["source_ledger"]) - report["domains"].keys()
            ),
            "remaining_pair_obligations": remaining,
            "unfinished_witnesses_or_exclusions": True,
        }]
    costs["search_and_verification_s"] = max(0.0, perf_counter() - started - costs["embedding_s"] - costs["morphology_s"])
    costs["paired_verifier_s"] = ledger.seconds
    return report, costs
