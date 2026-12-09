"""Independent coordinate enumeration for the registered synthetic observable domain."""

from collections import Counter, defaultdict
from math import isfinite

from scripts.xt2_sample_contract import (
    GAP, INSERT, K, LEFT, MAX_CHECKS, MAX_PLACEMENTS, MIN_STARTS, READ, RIGHT, digest, encoded, validate,
)


def placement_scan(sequence, first, second):
    """Enumerate every possible start directly from the two original reads."""
    delta = INSERT - READ
    for index in range(len(sequence) - INSERT + 1):
        if sequence[index : index + READ] == first and sequence[index + delta : index + INSERT] == second:
            yield [index, index + delta, INSERT]


def raw_records(payload):
    records = []
    for row in validate(payload):
        first = row["r1"]
        second = row["r2"][::-1].translate(str.maketrans("ATCG", "TAGC"))
        span = first + second[-(INSERT - READ) :]
        if list(placement_scan(span, first, second)) != [[0, INSERT - READ, INSERT]]:
            raise ValueError("inconsistent raw pair")
        records.append((row["fragment_id"], span, first, second))
    return records


def copy_bounds(spans):
    copies = defaultdict(int)
    for span in spans:
        for word, count in Counter(span[index:index + K] for index in range(len(span) - K + 1)).items():
            copies[word] = max(copies[word], count)
    return {word: count for word, count in copies.items() if count > 1}


def closed_reference(spans):
    cores = defaultdict(list)
    for span in spans:
        markers = [[i for i in range(len(span) - len(word) + 1) if span.startswith(word, i)]
                   for word in (LEFT, RIGHT)]
        if any(len(positions) != 1 for positions in markers):
            return None
        (left,), (right,) = markers
        if left + len(LEFT) > right:
            return None
        cores[span[left : right + len(RIGHT)]].append((span, -left))

    paths, starts, members, expansions = {}, {}, {}, []
    for core, placed in sorted(cores.items()):
        name = digest(core.encode())
        origin = -min(position for _, position in placed)
        coordinates = {}
        for span, position in placed:
            for index, base in enumerate(span, position + origin):
                if coordinates.setdefault(index, base) != base:
                    return {"label": None, "reason": "independent_flank_conflict"}
        sequence = "".join(coordinates[i] for i in range(len(coordinates)))
        paths[name] = {"sequence": sequence, "origin": origin, "observed_core": core,
                       "observed_repeat_copies": copy_bounds([core])}
        starts[name] = sorted({(position, position + INSERT - READ) for _, position in placed})
        members[name] = [digest(span.encode()) for span, _ in placed]
        expansions.append({"kind": "closed_path", "target": name})
    supported = sorted(name for name, offsets in starts.items() if len(offsets) >= MIN_STARTS)
    if len(supported) >= 2:
        label = "multi"
    elif len(cores) == len(supported) == 1:
        label = "single"
    else:
        return {"label": None, "reason": "insufficient_independent_starts"}
    expansions.append({"kind": "composition", "target": "closed"})
    return {
        "label": label, "reason": "independent_bracket_scan", "paths": paths, "starts": starts,
        "members": members, "region_order": list(members), "supporting_candidates": supported,
        "hypotheses": [sorted(paths)], "expansions": expansions, "structure_checks": [], "skipped": [],
        "stop_reason": "complete_bracket_coverage",
    }


def aligned_track(spans):
    """Independent open feasibility proof with the original unique-shift guard."""
    anchor = spans[0]
    coordinates = {}
    for span in spans:
        placements = []
        for shift in range(-INSERT + 80, INSERT - 79):
            low, high = max(0, shift), min(INSERT, shift + INSERT)
            if anchor[low:high] == span[low - shift : high - shift]:
                placements.append(shift)
        if len(placements) != 1:
            return None
        for index, base in enumerate(span, placements[0]):
            if coordinates.setdefault(index, base) != base:
                return None
    return "".join(coordinates[index] for index in range(min(coordinates), max(coordinates) + 1))


def open_components(spans):
    """Separate disjoint directed-word components using set intersection."""
    words = {span: {span[index:index + K] for index in range(len(span) - K + 1)} for span in spans}
    pending = set(spans)
    while pending:
        seed = min(pending)
        pending.remove(seed)
        members = [seed]
        for span in members:
            neighbours = {candidate for candidate in pending if words[span] & words[candidate]}
            pending.difference_update(neighbours)
            members.extend(sorted(neighbours))
        yield sorted(members)


def witness_expansions(spans, aligned, name, region, checks, expansions):
    """Reconstruct the required construction ledger by enumerating every overlap coordinate."""
    blocks = []
    for span in spans:
        signature = digest(span.encode())
        for index, block in enumerate(blocks):
            contained = any(all(span[i] == block[start + i] for i in range(INSERT))
                            for start in range(len(block) - INSERT + 1))
            checks.append(dict(kind="containment", region=region, skeleton=signature, block=index,
                               matched=contained))
            if contained:
                break
        else:
            choices = []
            for index, block in enumerate(blocks):
                trials = (
                    (size, side, end, beginning) for size in range(INSERT - 1, K - 1, -1)
                    for side, end, beginning in (("append", block, span), ("prepend", span, block))
                )
                for size, side, end, beginning in trials:
                    offset = len(end) - size
                    if offset < 0 or end[offset:offset + K] != beginning[:K]:
                        continue
                    matched = all(end[offset + i] == beginning[i] for i in range(size))
                    checks.append(dict(kind="overlap", region=region, skeleton=signature, block=index,
                                       size=size, side=side, matched=matched))
                    if matched:
                        choices.append((size, index, side))
                        break
            if not choices:
                blocks.append(span)
                expansions.append(dict(kind="seed_block", target=region, skeleton=signature))
                continue
            size, index, side = max(choices)
            expansions.append(dict(kind="extend_block", target=region, skeleton=signature, block=index,
                                   size=size, side=side))
            block = blocks[index]
            left, right = (block, span) if side == "append" else (span, block)
            blocks[index] = left[:len(left) - size] + right
    expansions.append(dict(kind="island_path", target=name))
    return aligned == ("N" * GAP).join(blocks)


def open_reference(spans):
    if any(LEFT in span or RIGHT in span for span in spans):
        return {"label": None, "reason": "no_scope_closure"}
    components = list(open_components(spans))
    if len(components) != 2 or any(len(group) < MIN_STARTS for group in components):
        return {"label": None, "reason": "independent_open_witness_missing"}
    paths, members, region_order = {}, {}, []
    checks, expansions, skips = [], [], []
    for group in components:
        track = aligned_track(group)
        region = digest(group[0].encode())
        island = "island_" + region
        if track is None or not witness_expansions(group, track, island, region, checks, expansions):
            return {"label": None, "reason": "independent_alignment_conflict"}
        paths[island] = {"sequence": track, "origin": 0, "observed_repeat_copies": copy_bounds(group)}
        members[island] = [digest(span.encode()) for span in group]
        region_order.append(region)
    (left_name, right_name) = paths
    left, right = (path["sequence"] for path in paths.values())
    second_start = len(left) + GAP
    extra_start = second_start + len(right) + GAP
    paths["one_with_repeat"] = {
        "sequence": left + "N" * GAP + right + "N" * GAP + left, "origin": 0,
        "observed_repeat_copies": copy_bounds(spans),
        "hypothetical_copy": {"path": left_name, "start": extra_start},
        "hypothetical_bridges": [[len(left), second_start], [extra_start - GAP, extra_start]],
    }
    expansions.extend(({"kind": "open_repeat_path", "target": "one_with_repeat"},
                       {"kind": "composition", "target": "open_single"},
                       {"kind": "composition", "target": "open_multi"}))
    for own, other in ((left_name, right_name), (right_name, left_name)):
        skips.extend(dict(path=other, skeleton=signature, reason="disjoint_directed_kmer_components",
                          possible_label_effect=[]) for signature in members[own])
    islands = sorted(members)
    skips.append({
        "family": "open_islands", "reason": "two_feasible_labels_are_monotone_under_more_choices",
        "regions": islands, "unexpanded": ["island_orders", "partitions", "extra_copies", "bridge_bases"],
        "requires": sorted([signature, path] for name, found in members.items() for signature in found
                           for path in (name, "one_with_repeat")),
        "labels_retained": ["single", "multi"], "possible_label_effect": [],
    })
    return {
        "label": "unresolved", "reason": "independent_single_and_multi_witnesses",
        "paths": paths, "members": members, "region_order": region_order, "skipped": skips,
        "hypotheses": [["one_with_repeat"], islands], "expansions": expansions, "structure_checks": checks,
        "stop_reason": "both_compositions_feasible",
    }


def reference(payload):
    records = raw_records(payload)
    pairs = {span: (first, second) for _, span, first, second in records}
    spans = sorted(pairs)
    result = closed_reference(spans) or open_reference(spans)
    if result["label"] is None:
        return result

    open_case = result["label"] == "unresolved"
    memberships = {signature: name for name, members in result["members"].items() for signature in members}
    domains = {}
    rejected = defaultdict(lambda: defaultdict(list))
    starts = defaultdict(set)
    for span, pair in pairs.items():
        signature = digest(span.encode())
        owner = memberships[signature]
        required = [owner, "one_with_repeat"] if open_case else [owner]
        all_placements = {}
        for name, path in result["paths"].items():
            origin = path["origin"]
            placements = [[first - origin, second - origin, insert]
                          for first, second, insert in placement_scan(path["sequence"], *pair)]
            if placements:
                all_placements[name] = placements
            elif not open_case:
                rejected[owner][name].append(signature)
        if (set(all_placements) != set(required)
                or any(len(found) > MAX_PLACEMENTS for found in all_placements.values())
                or (not open_case and len(all_placements[owner]) != 1)):
            return {"label": None, "reason": "independent_placement_conflict"}
        starts[owner].add(tuple(all_placements[owner][0][:2]))
        domains[signature] = [[name, *placement] for name in required for placement in all_placements[name]]
    if open_case and any(len(offsets) < MIN_STARTS for offsets in starts.values()):
        return {"label": None, "reason": "insufficient_independent_starts"}
    if not open_case and result["starts"] != {k: sorted(v) for k, v in starts.items()}:
        return {"label": None, "reason": "independent_start_conflict"}
    if not open_case:
        # The raw two-read scan has tested the entire skeleton × path grid.
        # Group identical rejection sets and bind each group to its bracket owner.
        for owner, exclusions in sorted(rejected.items()):
            paths = sorted(exclusions)
            members = sorted(result["members"][owner])
            if paths != sorted(result["paths"].keys() - {owner}) or any(
                sorted(exclusions[path]) != members for path in paths
            ):
                return {"label": None, "reason": "independent_cross_core_conflict"}
            result["skipped"].append({
                "source_path": owner, "skeletons": members, "excluded_paths": paths,
                "pair_count": len(members) * len(paths),
                "reason": "distinct_observed_complete_brackets", "possible_label_effect": [],
            })
    result["starts"] = {name: sorted(offsets) for name, offsets in starts.items()}
    result["domains"] = domains
    result["structure_checks"] = [
        dict(kind="input_overlap", skeleton=digest(span.encode()), matched=True) for span in spans
    ] + result["structure_checks"]
    return result


def scheduled_checks(expected, order, sources):
    """Enumerate charged obligations, including every skeleton with a forced placement."""
    checks = []
    open_case = expected["label"] == "unresolved"
    if open_case:
        for region in expected["region_order"]:
            island = "island_" + region
            for signature in expected["members"][island]:
                checks.append({
                    "skeleton": signature, "path": island, "witness_molecules": sorted(sources[signature]),
                    "method": "prototype", "purpose": "island_coordinates",
                    "placements": [item[1:] for item in expected["domains"][signature] if item[0] == island],
                    "overflow": False,
                })
    qualified = 0
    for region in order:
        name = "island_" + region if open_case else region
        members = expected["members"][name]
        for index, signature in enumerate(members):
            domains = expected["domains"][signature]
            path = "one_with_repeat" if open_case else name
            checks.append({
                "skeleton": signature, "path": path, "witness_molecules": sorted(sources[signature]),
                "method": "prototype" if open_case or (index < MIN_STARTS and qualified < 2) else "exact_slice",
                "placements": [item[1:] for item in domains if item[0] == path], "overflow": False,
            })
        qualified += len(expected["starts"][name]) >= MIN_STARTS
    return checks


SHAPE_COMPONENTS = ("trajectory", "density_change", "paired_vector")


def shape_reference(payload, expected, sources):
    """Recompute attribution from the frozen cloud and independently scanned placements."""
    import numpy as np

    from helixatlas_path.xt2_m1_prototype import Fragment, PointCloud, PrototypeConfig

    config = PrototypeConfig(insert_center=INSERT, insertion_tolerance=0)
    fragments = {row["fragment_id"]: Fragment(**row) for row in validate(payload)}
    cloud = PointCloud(tuple(fragments.values()), config)
    features = {}
    for region in expected["region_order"]:
        path = "island_" + region if expected["label"] == "unresolved" else region
        positions = {
            signature: min(placement[1] for placement in expected["domains"][signature] if placement[0] == path)
            for signature in expected["members"][path]
        }
        ordered = [fragments[identity] for signature in sorted(positions, key=positions.get)
                   for identity in sources[signature]]
        pairs = np.asarray([cloud.pair(fragment) for fragment in ordered])
        midpoints = pairs.mean(axis=1)
        turns = np.linalg.norm(np.diff(midpoints, n=2, axis=0), axis=1)
        radii = [np.linalg.norm(cloud.neighbourhood(first, config.neighbours) - first, axis=1).mean()
                 for first, _ in pairs]
        radius_changes = np.abs(np.diff(radii))
        tangents = [1.0 - abs(float(cloud.tangent(first) @ cloud.tangent(second))) for first, second in pairs]
        residuals = [np.linalg.norm(second - first - cloud.paired_trend(fragment)[0])
                     for (first, second), fragment in zip(pairs, ordered)]
        features[region] = {
            "trajectory": float(np.mean(tangents)) + (float(turns.mean()) if turns.size else 0),
            "density_change": float(radius_changes.mean()) if radius_changes.size else 0,
            "paired_vector": float(np.mean(residuals)),
        }
    return features


def audit_shape(payload, expected, sources, shape, order):
    if not isinstance(shape, dict) or set(shape) != set(expected["region_order"]):
        return False
    for row in shape.values():
        if (not isinstance(row, dict) or set(row) != {*SHAPE_COMPONENTS, "priority"}
                or any(type(value) not in (int, float) or not isfinite(value) for value in row.values())
                or row["priority"] != sum(row[key] for key in SHAPE_COMPONENTS)):
            return False
    actual = shape_reference(payload, expected, sources)
    if any(shape[region][component] != value for region, row in actual.items() for component, value in row.items()):
        return False
    return order == sorted(expected["region_order"], key=lambda region: -sum(actual[region].values()))


def audit_sphere(records, sources, edges, sphere):
    kmer_sources = defaultdict(set)
    for identity, _, first, second in records:
        for read in (first, second):
            for index in range(READ - K + 1):
                kmer_sources[read[index:index + K]].add(identity)
    predecessor, successor = Counter(), Counter()
    for word in kmer_sources:
        successor[word[:-1]] += 1
        predecessor[word[1:]] += 1
    segments = sphere["observed_segments"]
    if ([item["id"] for item in segments] != list(range(len(segments))) or sphere["segments"] != len(segments)
            or sphere["edges"] != len(edges) or sphere["anchor_read_segment_queries"] != 2 * len(records) * len(segments)):
        return False
    seen = Counter()
    for segment in segments:
        sequence = segment["sequence"]
        words = [sequence[index:index + K] for index in range(len(sequence) - K + 1)]
        if not words or any(word not in kmer_sources for word in words):
            return False
        if segment["molecules"] != sorted(set().union(*(kmer_sources[word] for word in words))):
            return False
        for node in (sequence[:K - 1], sequence[-K + 1:]):
            if predecessor[node] == successor[node] == 1:
                return False
        if any(predecessor[word[1:]] != 1 or successor[word[1:]] != 1 for word in words[:-1]):
            return False
        seen.update(words)
    if seen != Counter(dict.fromkeys(kmer_sources, 1)):
        return False

    prefixes, suffixes = defaultdict(set), defaultdict(set)
    for item in segments:
        prefixes[item["sequence"][:K - 1]].add(item["id"])
        suffixes[item["sequence"][-K + 1:]].add(item["id"])
    windows = {}
    for _, span, first, second in records:
        signature = digest(span.encode())
        if signature in windows:
            continue
        local = {item["id"] for item in segments if any(
            read[:40] in item["sequence"] or read[-40:] in item["sequence"] for read in (first, second)
        )}
        for _ in range(2):
            local |= {neighbour for index in local for neighbour in
                      prefixes[segments[index]["sequence"][-K + 1:]] | suffixes[segments[index]["sequence"][:K - 1]]}
        windows[signature] = sorted(local)
    return (sphere["expanded_seed_windows"] == len(sources) and sphere["seed_windows"] == windows
            and all(windows.values()))


def audit_prediction(payload, prediction, expected):
    """Require complete evidence and work ledgers from the independently enumerated domain."""
    if expected["label"] is None or prediction.get("status") == "resource_unresolved":
        return {"closed": False, "reason": "reference_or_prediction_incomplete"}
    try:
        valid = audit_certificate(payload, prediction, expected)
    except (KeyError, TypeError, ValueError, IndexError, OverflowError):
        valid = False
    return {"closed": valid, "reason": expected["reason"] if valid else "certificate_mismatch"}


def audit_certificate(payload, prediction, expected):
    if expected["label"] is None or prediction["status"] != expected["label"]:
        return False
    records = raw_records(payload)
    sources = defaultdict(list)
    edges = defaultdict(set)
    for identity, span, first, second in records:
        sources[digest(span.encode())].append(identity)
        for read in (first, second):
            for offset in range(READ - K):
                edges[read[offset:offset + K + 1]].add(identity)
    branch = Counter(edge[:-1] for edge in edges)
    join = Counter(edge[1:] for edge in edges)

    order = prediction["region_order"]
    if prediction["arm"] == "C":
        if order != expected["region_order"] or "shape" in prediction:
            return False
    elif prediction["arm"] == "D":
        if not audit_shape(payload, expected, sources, prediction["shape"], order):
            return False
    else:
        return False
    checks = scheduled_checks(expected, order, sources)
    prototype = sum(row["method"] == "prototype" for row in checks)
    structure = expected["structure_checks"]
    expansions = expected["expansions"]
    skips = expected["skipped"]
    open_case = expected["label"] == "unresolved"
    budget_used = len(checks) + len(structure) + len(expansions)
    required = {
        "paths": expected["paths"], "hypotheses": expected["hypotheses"], "domains": expected["domains"],
        "start_support": expected["starts"], "bracketed_start_support": {} if open_case else expected["starts"],
        "reason": expected["stop_reason"], "possible_label_changing_unprocessed": [],
        "checks": checks, "skipped": skips, "expansions": expansions, "structure_checks": structure,
        "source_ledger": {key: sorted(ids) for key, ids in sources.items()},
        "flow": {key: sorted(ids) for key, ids in edges.items()}, "molecule_count": len(records),
        "skeleton_count": len(sources), "region_count": len(order), "composition_states": len(expected["hypotheses"]),
        "assignment_rule": "one placement per molecule in each hypothesis",
        "candidate_states": len(expansions) + sum(row["kind"] == "overlap" for row in structure),
        "verification_count": len(checks) + len(structure),
        "work": {
            "budget_used": budget_used, "expanded_objects": len(expansions),
            "advanced_pair_checks": prototype, "prototype_calls": prototype, "exact_pair_slices": len(checks) - prototype,
            "emitted_pair_placements": sum(len(row["placements"]) for row in checks),
            "light_structure_checks": len(structure), "input_pair_overlap_checks": len(sources),
            "pending_pair_obligations": 0,
            "reused_molecule_checks": sum(len(sources[row["skeleton"]]) - 1 for row in checks),
            "reused_shape_tracks": len(order) if open_case and prediction["arm"] == "D" else 0,
            "unverified_pair_obligations": sum(row.get("pair_count", int("skeleton" in row)) for row in skips),
            "unverified_open_families": int(open_case),
        },
    }
    if not open_case:
        required["supporting_regions"] = expected["supporting_candidates"]
    sphere = prediction["sphere"]
    return (budget_used <= MAX_CHECKS
            and all(encoded(prediction[key]) == encoded(value) for key, value in required.items())
            and sphere["branch_vertices"] == sum(count > 1 for count in branch.values())
            and sphere["join_vertices"] == sum(count > 1 for count in join.values())
            and audit_sphere(records, sources, edges, sphere))
