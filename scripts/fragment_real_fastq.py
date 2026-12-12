"""Audit bounded raw paired FASTQ neighborhoods and calibrate observed insert geometry."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import asdict, replace
from itertools import count, islice
import json
from pathlib import Path
from time import perf_counter
from zlib import crc32

from helixatlas_caller.caller import _open_text, _read_identity
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_multi_seed import _swap
from scripts.fragment_occurrence import infer_occurrences, infer_rooted_seed_frames, literal_anchor
from scripts.fragment_placed_quality import audit_placed_quality
from scripts.fragment_seed_geometry import bridge_quality_supported, find_seed_bridges


def fastq_pairs(left, right):
    with _open_text(left) as first, _open_text(right) as second:
        for number in count(1):
            records = [tuple(source.readline().rstrip("\r\n") for _ in range(4)) for source in (first, second)]
            if not any(any(record) for record in records):
                return
            if any(not header.startswith("@") or not plus.startswith("+") or not sequence
                   or len(sequence) != len(quality) for header, sequence, plus, quality in records):
                raise ValueError(f"malformed paired FASTQ at record {number}")
            identities = [_read_identity(record[0]) for record in records]
            if (identities[0][0] != identities[1][0] or identities[0][1] not in (None, "1")
                    or identities[1][1] not in (None, "2")):
                raise ValueError(f"unmatched physical pair at record {number}")
            yield PairObservation(identities[0][0], records[0][1].upper(), records[1][1].upper(),
                                  records[0][3], records[1][3])


def seed_offset(row, overlap):
    left, right = row.r1, reverse_complement(row.r2)
    matches = []
    at = left.find(right[:overlap])
    while at != -1 and at <= len(left) - overlap:
        if left[at:] == right[:len(left) - at]:
            matches.append(at)
        at = left.find(right[:overlap], at + 1)
    return matches[0] if len(matches) == 1 else None


def quantiles(values):
    ordered = sorted(values)
    return [ordered[round(q * (len(ordered) - 1))] for q in (0.05, 0.5, 0.95)] if ordered else None


def arms(row):
    return row.r1, reverse_complement(row.r2)


def admissible_seed_quality(seed, overlap, seed_is_observation):
    if seed_is_observation:
        return all(any(min(quality[i:i + overlap]) >= "5" for i in range(len(quality) - overlap + 1))
                   for quality in (seed.q1, seed.q2))
    return min(seed.q1 + seed.q2) >= "5"


def make_index(pool, k, stride):
    postings = defaultdict(list)
    for index, row in enumerate(pool):
        for mate, strand in enumerate(arms(row)):
            for at in range(0, len(strand) - k + 1, stride):
                postings[strand[at:at+k]].append((index, mate, at))
    return postings


class _MaskedPostings:
    """Remove fully excluded index entries without rebuilding the index."""

    def __init__(self, postings, excluded):
        self.postings = postings
        self.excluded = excluded
        self.cache = {}

    def get(self, token, default):
        if token not in self.cache:
            self.cache[token] = tuple(hit for hit in self.postings.get(token, default) if hit[0] not in self.excluded)
        return self.cache[token]


class GroupedRecruitment:
    """Index equivalent paired observations once while retaining all physical members."""

    def __init__(self, pool, k, stride):
        slots = {}
        members = []
        rows = []
        by_id = {}
        self.group_by_id = {}
        for row in pool:
            previous = by_id.get(row.pair_id)
            if previous is not None:
                if previous != row:
                    raise ValueError(f"conflicting observations for physical pair {row.pair_id!r}")
                continue
            by_id[row.pair_id] = row
            signature = row.r1, row.r2, row.q1, row.q2
            group = slots.setdefault(signature, len(members))
            if group == len(members):
                members.append([])
            self.group_by_id[row.pair_id] = group
            members[group].append(len(rows))
            rows.append(row)
        self.rows = tuple(rows)
        self.members = tuple(tuple(group) for group in members)
        self.representatives = tuple(self.rows[group[0]] for group in self.members)
        self.postings = make_index(self.representatives, k, stride)
        self.k = k

    def _seed_only_group(self, seed, masked):
        group = self.group_by_id.get(seed.pair_id)
        if group is not None and len(self.members[group]) - masked[group] == 1:
            return group
        return None

    def direct_starts(self, seed, offset, config):
        return direct_seed_starts(seed, offset, self.representatives, self.postings, self.k, config,
                                  skip_index=self._seed_only_group(seed, Counter()), exclude_seed_id=False)

    def recruit(self, seed, overlap, maximum, *, seed_is_observation=False, excluded_ids=(), unresolved_ids=None):
        excluded = frozenset(excluded_ids)
        masked = Counter(self.group_by_id[name] for name in excluded if name in self.group_by_id)
        fully_masked = {i for i, count in masked.items() if count == len(self.members[i])}
        postings = _MaskedPostings(self.postings, fully_masked) if fully_masked else self.postings
        seed_only = None if seed.pair_id in excluded else self._seed_only_group(seed, masked)
        seen, status = _recruit_options(seed, self.representatives, postings, self.k, overlap, maximum,
                                       seed_is_observation=seed_is_observation, skip_index=seed_only,
                                       exclude_seed_id=False)
        context = []
        swapped = set()
        ambiguous = 0
        for group, options in seen.items():
            for index in self.members[group]:
                row = self.rows[index]
                if row.pair_id == seed.pair_id or row.pair_id in excluded:
                    continue
                if len(options) != 1:
                    ambiguous += 1
                    if unresolved_ids is not None:
                        unresolved_ids.append(row.pair_id)
                elif options == {1}:
                    context.append((index, _swap(row)))
                    swapped.add(row.pair_id)
                else:
                    context.append((index, row))
        return tuple(row for _, row in sorted(context)), frozenset(swapped), ambiguous, status


def direct_seed_starts(seed, offset, pool, postings, k, config, *, skip_index=None, exclude_seed_id=True):
    """Find distinct paired start proposals directly supported by either seed arm."""
    roots = tuple(zip((0, offset), arms(seed), strict=True))
    positions = defaultdict(lambda: (set(), set()))
    checked = set()
    for origin, root in roots:
        for at in range(len(root) - k + 1):
            word = root[at:at + k]
            for flipped, token in enumerate((word, reverse_complement(word))):
                hits = postings.get(token, ())
                if len(hits) > 80:
                    continue
                for index, raw_mate, start in hits:
                    row = pool[index]
                    if index == skip_index or (exclude_seed_id and row.pair_id == seed.pair_id):
                        continue
                    raw = row.r1 if raw_mate == 0 else reverse_complement(row.r2)
                    if flipped:
                        raw, start = reverse_complement(raw), len(raw) - start - k
                    coordinate = origin + at - start
                    key = index, flipped, raw_mate, coordinate
                    if (key in checked or not config.minimum_start <= coordinate <= config.maximum_start):
                        continue
                    checked.add(key)
                    if (all(agrees(other, raw, coordinate - begin, 0) for begin, other in roots)
                            and any(agrees(other, raw, coordinate - begin, config.overlap)
                                    for begin, other in roots)):
                        positions[index, flipped][raw_mate ^ flipped].add(coordinate)

    layouts = defaultdict(set)
    for (index, flipped), (lefts, rights) in positions.items():
        row = _swap(pool[index]) if flipped else pool[index]
        left, right = arms(row)
        for a in lefts:
            for b in rights:
                if (a <= b and config.minimum_insert <= b - a + len(right) <= config.maximum_insert
                        and agrees(left, right, b - a, 0)):
                    layouts[index].add((flipped, a, b))
    return {only[1:] for options in layouts.values() if len(options) == 1 for only in options}


def _recruit_options(seed, pool, postings, k, overlap, maximum, *, seed_is_observation, skip_index=None,
                     exclude_seed_id=True):
    seen = {}
    front = (seed,)
    for hop in range(3):
        pending = defaultdict(set)
        for parent in front:
            for strand, quality in zip(arms(parent), (parent.q1, parent.q2[::-1]), strict=True):
                checked = set()
                for at in range(len(strand) - k + 1):
                    word = strand[at:at+k]
                    for swapped, token in enumerate((word, reverse_complement(word))):
                        hits = postings.get(token, ())
                        if len(hits) <= 80:
                            for index, mate, start in hits:
                                row = pool[index]
                                if (index == skip_index or (exclude_seed_id and row.pair_id == seed.pair_id)
                                        or swapped in pending[index]):
                                    continue
                                raw = row.r1 if mate == 0 else reverse_complement(row.r2)
                                if swapped:
                                    raw, start = reverse_complement(raw), len(raw) - start - k
                                relative = at - start
                                key = index, mate, swapped, relative
                                if key not in checked:
                                    checked.add(key)
                                    if seed_is_observation and hop == 0:
                                        supported = literal_anchor(strand, raw, relative, overlap, quality) is not None
                                    else:
                                        supported = agrees(strand, raw, relative, overlap)
                                    if supported:
                                        pending[index].add(swapped)
        pending = {index: options for index, options in pending.items() if options}
        fresh = pending.keys() - seen.keys()
        if len(seen.keys() | pending.keys()) > maximum:
            return {}, "proposal_budget"
        for index, options in pending.items():
            seen.setdefault(index, set()).update(options)
        front = tuple(_swap(pool[index]) if seen[index] == {1} else pool[index]
                      for index in sorted(fresh) if len(seen[index]) == 1)
        if not front:
            break
    return seen, "bounded"


def recruit(seed, pool, postings, k, overlap, maximum, *, seed_is_observation=False):
    """Propose both orientations from positioned words, retaining conflicting proposals as unknown."""
    seen, status = _recruit_options(seed, pool, postings, k, overlap, maximum, seed_is_observation=seed_is_observation)
    context = tuple(_swap(pool[index]) if options == {1} else pool[index]
                    for index, options in sorted(seen.items()) if len(options) == 1)
    swapped_ids = frozenset(pool[index].pair_id for index, options in seen.items() if options == {1})
    return context, swapped_ids, sum(len(options) > 1 for options in seen.values()), status


def reference_validation(path, training):
    with _open_text(path) as handle:
        header = handle.readline()
        lines = [line.strip().upper() for line in handle if line.strip()]
    if not header.startswith(">") or any(line.startswith(">") for line in lines):
        raise ValueError("validation expects a single independent reference chromosome")
    template = "".join(lines)
    references = (template, reverse_complement(template))
    length = len(template)
    prefix_length = 22
    prefixes = {strand[:prefix_length] for row in training for strand in arms(row)}
    lookup = []
    for text in references:
        matches = defaultdict(list)
        for start in range(len(text) - prefix_length + 1):
            prefix = text[start:start+prefix_length]
            if prefix in prefixes:
                matches[prefix].append(start)
        lookup.append(matches)

    def find_one(orientation, word):
        text = references[orientation]
        if word[:prefix_length] in prefixes:
            choices = [start for start in lookup[orientation][word[:prefix_length]] if text.startswith(word, start)]
            return choices[0] if len(choices) == 1 else None
        start = text.find(word)
        return start if start >= 0 and text.find(word, start + 1) < 0 else None

    def map_pair(row):
        a, b = arms(row)
        choices = []
        for orient in range(len(references)):
            left, right = find_one(orient, a), find_one(orient, b)
            if left is not None and right is not None and 0 <= right - left <= 900:
                choices.append((orient, left, right))
        return choices[0] if len(choices) == 1 else None

    def directly_supported(seed, root, offset, pool, config):
        orientation, origin, _ = root
        intervals = ((origin, origin + len(seed.r1)), (origin + offset, origin + offset + len(seed.r2)))
        max_end = max(end for _, end in intervals)
        min_start = max(0, origin + config.overlap - len(seed.r1))
        local = references[orientation][min_start:max_end + len(seed.r2) - config.overlap]
        supported = {}
        for row in pool:
            if row.pair_id == seed.pair_id:
                continue
            for candidate in (row, _swap(row)):
                a, b = arms(candidate)
                if a not in local or b not in local:
                    continue
                mapped = map_pair(candidate)
                if mapped is None or mapped[0] != orientation:
                    continue
                left, right = mapped[1:]
                if (not config.minimum_insert <= right - left + len(b) <= config.maximum_insert
                        or not all(config.minimum_start <= start - origin <= config.maximum_start
                                   for start in (left, right))):
                    continue
                if all(any(min(start + size, arm_end) - max(start, arm_start) >= config.overlap
                           for arm_start, arm_end in intervals) for start, size in ((left, len(a)), (right, len(b)))):
                    supported[row.pair_id] = (left - origin, right - origin)
        return supported

    bins = [0] * (length // 20_000)
    inserts = []
    for row in training:
        placement = map_pair(row)
        if placement is None:
            continue
        orient, a, b = placement
        inserts.append(b - a + len(row.r2))
        coordinate = length - a - len(row.r1) if orient else a
        if coordinate // 20_000 < len(bins):
            bins[coordinate // 20_000] += 1
    return map_pair, directly_supported, {"training_pairs": len(training), "unique_exact_pairs": len(inserts),
                                          "reference_insert_p05_p50_p95": quantiles(inserts),
                                          "pairs_per_complete_20kb_bin_p05_p50_p95": quantiles(bins)}


def summarize_fit(fit, swapped_ids, audit_quality, *, audit_search_cost=False):
    growth = fit.inference.growth
    placements = []
    for name, molecule in growth.molecules.items():
        if molecule.local:
            members = fit.owners[name]
            placements.append({"representative": name, "physical_ids": members,
                               "mate_order_swapped_ids": sorted(swapped_ids.intersection(members)),
                               "locally_proved_starts": sorted({layout.starts for layout in molecule.local})})
    result = {"status": fit.inference.status, "overlap_checks": fit.overlap_checks,
              "growth_status": growth.status, "growth_operations": growth.operations,
              "expanded_layouts": fit.expanded_layouts, "capacity_mode": fit.capacity_mode,
              "physical_placed": sum(len(group["physical_ids"]) for group in placements),
              "placement_groups": placements, "minimum_local_paths": fit.inference.minimum_paths,
              "second_mate_anchor_proofs": sum(any(a.parent is None and a.mate == 1 for a in p.anchors)
                                               for proofs in growth.proofs.values() for p in proofs)}
    if fit.resource_stage is not None:
        result["resource_stage"] = fit.resource_stage
    if audit_search_cost:
        histories = {id(row.fit): row.fit for row in fit.inference.explanations}
        result["search_cost"] = {
            "index_seconds": fit.index_seconds,
            "geometry_seconds": fit.recognize_seconds,
            "solve_seconds": fit.solve_seconds,
            "complete_boundary_fits": len(histories),
            "complete_boundary_transitions": sum(row.transitions_checked for row in histories.values()),
            "peak_boundary_states": max((row.peak_states for row in histories.values()), default=None),
        }
    if audit_quality:
        result["placed_quality"] = audit_placed_quality(fit)
    return result


def check_reference_placements(report, mapper, root, observations, *, exclude_seed=None):
    checked = discordant = 0
    if root is not None:
        by_id = {row.pair_id: row for row in observations}
        for group in report["placement_groups"]:
            if group["representative"] == exclude_seed:
                continue
            location = mapper(by_id[group["representative"]])
            if location is None or location[0] != root[0]:
                continue
            physical_count = len(group["physical_ids"])
            truth = (location[1] - root[1], location[2] - root[1])
            group["reference_starts"] = truth
            checked += physical_count
            if truth not in group["locally_proved_starts"]:
                discordant += physical_count
    report.update(reference_seed_unique=root is not None, reference_positions_checked=checked,
                  reference_positions_absent=discordant)


def audit_detached_seed(seed, context, swapped_ids, config, audit_quality, *, alternative_budget=8,
                        rooted_fallback=False, seed_is_observation=False, path_state="columns",
                        audit_search_cost=False):
    candidates = find_seed_bridges(seed, context, config)
    result = {"status": "seed_frame_unresolved", "symbolic_seed_frame_retained": True,
              "witnessed_seed_offsets": list(candidates), "seed_frame_alternatives": []}
    rooted_fits = None
    if not candidates and rooted_fallback:
        status, candidates, rooted_fits = infer_rooted_seed_frames(
            seed, context, config, alternative_budget=alternative_budget, seed_is_observation=seed_is_observation,
            path_state=path_state)
        result.update(status=status, witnessed_seed_offsets=list(candidates))
    if len(candidates) > alternative_budget:
        return result | {"status": "seed_frame_budget"}
    alternatives_by_id = defaultdict(set)
    for witnesses in candidates.values():
        for bridge in witnesses:
            alternatives_by_id[bridge.molecule].add((bridge.offset, bridge.starts))
    raw = {row.pair_id: row for row in context}
    for offset, witnesses in candidates.items():
        # Any verified certificate initializes this coordinate frame. The
        # local evaluator uses the complete observation pool and keeps its
        # placement alternatives, including all possible witness placements.
        fit = (infer_occurrences(seed, context, config, compress_allocations=True, seed_bridge=witnesses[0],
                                 seed_is_observation=seed_is_observation, path_state=path_state)
               if rooted_fits is None else rooted_fits[offset])
        evaluated = summarize_fit(fit, swapped_ids, audit_quality, audit_search_cost=audit_search_cost)
        placements = {name: group["locally_proved_starts"] for group in evaluated["placement_groups"]
                      for name in group["physical_ids"]}
        unique = [witness for witness in witnesses if len(alternatives_by_id[witness.molecule]) == 1]
        frame = evaluated | {
            "seed_offset": offset, "seed_insert": offset + len(seed.r2),
            "bridge_certificates": [asdict(witness) for witness in witnesses]}
        if seed_is_observation:
            frame["seed_counted_as_physical_observation"] = seed.pair_id in placements
        if rooted_fits is None:
            frame.update(bridge_kind="direct", distinct_bridge_start_count=len({witness.starts for witness in unique}),
                         q20_distinct_bridge_start_count=len({witness.starts for witness in unique
                                                             if bridge_quality_supported(seed, witness, raw[witness.molecule], 20)}),
                         bridges_retained_by_local_growth=[asdict(witness) for witness in witnesses
                                                          if witness.starts in placements.get(witness.molecule, ())])
        else:
            frame.update(bridge_kind="r1_rooted_layouts",
                         bridges_retained_by_local_growth=[asdict(witness) for witness in witnesses if all(
                             layout.starts in placements.get(layout.molecule, ()) for layout in witness.required_layouts)])
        result["seed_frame_alternatives"].append(frame)
    if candidates:
        result["status"] = "witnessed_seed_frames"
    return result


def run(left, right, *, max_pairs, seeds, reference=None, length=150, maximum_context=1000, trim_151=False,
        growth_budget=300_000, audit_quality=False, insert_calibration=None, minimum_seed_starts=0,
        seed_screen_budget=1500, seed_ids=None, detached_seeds=False, rooted_seed_fallback=False,
        seed_is_observation=False, path_state="columns", audit_search_cost=False, early_contexts=False,
        early_reuse_index=False, group_identical_neighbors=False):
    started = perf_counter()
    if detached_seeds and minimum_seed_starts:
        raise ValueError("direct-start screening requires a literal seed overlap")
    if rooted_seed_fallback and not detached_seeds:
        raise ValueError("rooted fallback requires detached seed auditing")
    if path_state not in ("columns", "constraints"):
        raise ValueError("unknown boundary state mode")
    if early_reuse_index and not early_contexts:
        raise ValueError("index reuse requires early context auditing")
    if early_contexts:
        if detached_seeds or not seed_is_observation:
            raise ValueError("early context auditing requires a directly framed full seed observation")
        from scripts.fragment_context_early import EarlyContextProbe
    overlap, k, stride = 38, 25, 10
    counts, pool, training, insert = Counter(), [], [], []
    calibration_by_id = {} if group_identical_neighbors else None
    normalized = 0
    for row in islice(fastq_pairs(left, right), max_pairs):
        lengths = len(row.r1), len(row.r2)
        counts[lengths] += 1
        if trim_151 and lengths == (151, 151):
            row = replace(row, r1=row.r1[:150], r2=row.r2[:150], q1=row.q1[:150], q2=row.q2[:150])
            normalized += 1
        if len(row.r1) != length or len(row.r2) != length or set(row.r1 + row.r2) - set("ACGT"):
            continue
        if crc32(row.pair_id.encode()) % 8 == 0:
            if calibration_by_id is not None:
                previous = calibration_by_id.get(row.pair_id)
                if previous is not None:
                    if previous != row:
                        raise ValueError(f"conflicting observations for physical pair {row.pair_id!r}")
                    continue
                calibration_by_id[row.pair_id] = row
            offset = seed_offset(row, overlap)
            if offset is not None:
                insert.append(length + offset)
            if len(training) < 5000:
                training.append(row)
        else:
            pool.append(row)
    result = {"scanned_pairs": sum(counts.values()), "length_pairs": [[*key, n] for key, n in counts.most_common()],
              "normalized_151_pairs": normalized,
              "discovery_pairs": len(pool), "overlapping_calibration_pairs": len(insert),
              "overlap_insert_p05_p50_p95": quantiles(insert), "windows": [],
              "genome_copy_status": "genome_copy_unresolved"}
    if seed_ids is not None:
        result["requested_seed_ids"] = sorted(seed_ids)
        result["requested_seeds_unresolved"] = sorted(seed_ids)
    if seed_is_observation:
        result["seed_role"] = "coordinate_anchor_and_one_observation"
    if path_state != "columns":
        result["path_state"] = path_state
    preflight = perf_counter()
    independent_span = None
    if reference is not None:
        mapper, directly_supported, calibration = reference_validation(reference, training)
        result["independent_reference_calibration"] = calibration
        if calibration["unique_exact_pairs"] >= 100:
            independent_span = calibration["reference_insert_p05_p50_p95"]
    if insert_calibration is not None:
        label = insert_calibration.get("run")
        portions = insert_calibration.get("insert_p05_p50_p95")
        proper_pairs = insert_calibration.get("proper_pairs_mapq30")
        if (not label or any(row.pair_id.partition(".")[0] != label for row in pool)
                or type(proper_pairs) is not int or proper_pairs < 100 or not isinstance(portions, list)
                or len(portions) != 3 or any(type(bp) is not int or bp < length for bp in portions)
                or portions != sorted(portions)):
            raise ValueError("expected a same-run independent paired calibration with at least 100 proper pairs")
        independent_span = portions
        result["independent_insert_calibration"] = {"run": label, "proper_pairs_mapq30": proper_pairs,
                                                     "insert_p05_p50_p95": portions}
    if not (insert or independent_span):
        status = "overlap_calibration_unresolved" if pool or training else "read_length_or_bases_unresolved"
        return result | {"status": status}
    ranges = []
    if insert:
        low, _, high = result["overlap_insert_p05_p50_p95"]
        ranges.append((max(length, low - 10), min(length * 2 - overlap, high + 10)))
    if independent_span:
        low, _, high = independent_span
        ranges.append((max(length, low - 10), high + 10))
    lower, upper = min(low for low, _ in ranges), max(high for _, high in ranges)
    geometry_source = "independent_reference_calibration" if independent_span else "exact_mate_overlap"
    config = GrowthConfig(overlap=overlap, minimum_insert=lower, maximum_insert=upper,
                          minimum_start=-350, maximum_start=400, maximum_hops=12, budget=growth_budget)
    calibrated = perf_counter()
    grouped = GroupedRecruitment(pool, k, stride) if group_identical_neighbors else None
    if grouped is not None:
        pool = grouped.rows
        postings = grouped.postings
        result["recruitment_index"] = {
            "mode": "exact_pair_groups", "physical_ids": len(pool),
            "indexed_groups": len(grouped.representatives), "postings": sum(map(len, postings.values())),
        }
    else:
        postings = make_index(pool, k, stride)
    if early_contexts:
        raw_indexes = {row.pair_id: index for index, row in enumerate(pool)}
    indexed = perf_counter()
    result["growth"] = {"allowed_start_interval": [config.minimum_start, config.maximum_start],
                        "insert_interval": [config.minimum_insert, config.maximum_insert],
                        "geometry_source": geometry_source, "operation_budget": config.budget}
    screened = 0
    for seed in pool:
        if len(result["windows"]) == seeds:
            break
        if seed_ids is not None and seed.pair_id not in seed_ids:
            continue
        offset = seed_offset(seed, overlap)
        if not admissible_seed_quality(seed, overlap, seed_is_observation):
            continue
        if detached_seeds:
            if offset is not None:
                continue
        elif offset is None or not config.minimum_insert <= length + offset <= config.maximum_insert:
            continue
        if minimum_seed_starts:
            if screened == seed_screen_budget:
                break
            screened += 1
            direct_starts = (grouped.direct_starts(seed, offset, config) if grouped is not None else
                             direct_seed_starts(seed, offset, pool, postings, k, config))
            if len(direct_starts) < minimum_seed_starts:
                continue
        if grouped is not None:
            unresolved_ids = []
            context, swapped_ids, uncertain_orientation, status = grouped.recruit(
                seed, overlap, maximum_context, seed_is_observation=seed_is_observation, unresolved_ids=unresolved_ids)
        else:
            context, swapped_ids, uncertain_orientation, status = recruit(
                seed, pool, postings, k, overlap, maximum_context, seed_is_observation=seed_is_observation)
        report = {"seed": seed.pair_id, "seed_insert": None if offset is None else length + offset,
                  "context": len(context),
                  "orientation_unresolved": uncertain_orientation, "status": status}
        if minimum_seed_starts:
            report["screen_direct_start_count"] = len(direct_starts)
        if grouped is not None:
            report["context_groups"] = len({grouped.group_by_id[row.pair_id] for row in context})
            report["orientation_unresolved_ids"] = sorted(unresolved_ids)
        if detached_seeds:
            report["symbolic_seed_frame_retained"] = True
            if status == "bounded":
                report.update(audit_detached_seed(seed, context, swapped_ids, config, audit_quality,
                                                  rooted_fallback=rooted_seed_fallback,
                                                  seed_is_observation=seed_is_observation, path_state=path_state,
                                                  audit_search_cost=audit_search_cost))
            if reference is not None:
                root = mapper(seed)
                report["reference_seed_offset"] = root[2] - root[1] if root is not None else None
                report["reference_offset_witnessed"] = (report["reference_seed_offset"]
                                                        in report.get("witnessed_seed_offsets", ()))
                for frame in report.get("seed_frame_alternatives", ()):
                    if frame["seed_offset"] == report["reference_seed_offset"]:
                        check_reference_placements(frame, mapper, root, context, exclude_seed=seed.pair_id)
        elif status == "bounded":
            probe = (EarlyContextProbe(seed, pool, raw_indexes, config, k=k, stride=stride, maximum_context=maximum_context,
                                       shared_index=postings if early_reuse_index else None, grouped_recruitment=grouped)
                     if early_contexts else None)
            fit = infer_occurrences(seed, context, config, compress_allocations=True, seed_mate_offset=offset,
                                    seed_is_observation=seed_is_observation, path_state=path_state,
                                    on_paired_frontier=probe)
            growth = fit.inference.growth
            report.update(summarize_fit(fit, swapped_ids, audit_quality, audit_search_cost=audit_search_cost))
            if probe is not None:
                report["early_contexts"] = probe.report(fit)
            if seed_is_observation:
                report["seed_counted_as_physical_observation"] = seed.pair_id in growth.molecules
            placements = report["placement_groups"]
            if reference is not None:
                root = mapper(seed)
                check_reference_placements(report, mapper, root, growth.observations, exclude_seed=seed.pair_id)
                if probe is not None:
                    provisional = set(report["early_contexts"]["provisional_seed_context_ids"])
                    checked, discordant = 0, 0
                    for group in placements:
                        if "reference_starts" not in group:
                            continue
                        confirmed = len(set(group["physical_ids"]) - provisional)
                        checked += confirmed
                        if group["reference_starts"] not in group["locally_proved_starts"]:
                            discordant += confirmed
                    report.update(reference_nonprovisional_checked=checked,
                                  reference_nonprovisional_absent=discordant)
                if root is not None:
                    direct = directly_supported(seed, root, offset, pool, config)
                    proved = {name: group["locally_proved_starts"] for group in placements
                              for name in group["physical_ids"]}
                    report["reference_direct_support_count"] = len(direct)
                    report["reference_direct_support_missing"] = {
                        name: starts for name, starts in direct.items() if starts not in proved.get(name, ())}
        result["windows"].append(report)
    result["status"] = "bounded_audit" if result["windows"] else "seed_unresolved"
    if seed_ids is not None:
        result["requested_seeds_unresolved"] = sorted(seed_ids - {row["seed"] for row in result["windows"]})
    if minimum_seed_starts:
        result["seed_screen"] = {"examined": screened, "minimum_direct_starts": minimum_seed_starts,
                                 "maximum_examined": seed_screen_budget}
    result["read_and_index_seconds"] = preflight - started + indexed - calibrated
    if audit_search_cost:
        result["read_seconds"] = preflight - started
        result["index_seconds"] = indexed - calibrated
    result["calibration_seconds"] = calibrated - preflight
    result["total_seconds"] = perf_counter() - started
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("r1", type=Path)
    parser.add_argument("r2", type=Path)
    parser.add_argument("--max-pairs", type=int, default=120_000)
    parser.add_argument("--seeds", type=int, default=8)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--insert-calibration", type=Path, help="same-run independent mapped-pair calibration JSON")
    parser.add_argument("--length", type=int, default=150)
    parser.add_argument("--trim-151", action="store_true", help="remove only the final cycle from both 151 bp mates")
    parser.add_argument("--growth-budget", type=int, default=300_000)
    parser.add_argument("--audit-quality", action="store_true", help="audit independent starts at certified conflicts")
    parser.add_argument("--minimum-seed-starts", type=int, default=0,
                        help="screen seeds for this many distinct direct paired starts")
    parser.add_argument("--seed-screen-budget", type=int, default=1500)
    parser.add_argument("--seed-ids", type=Path, help="replay observed physical seed IDs from a text file")
    parser.add_argument("--detached-seeds", action="store_true",
                        help="audit seed frames joined by independent overlapping fragments")
    parser.add_argument("--rooted-seed-fallback", action="store_true",
                        help="try R1-rooted fragment paths when no direct fragment spans the seed")
    parser.add_argument("--seed-is-observation", action="store_true",
                        help="fit seed bases as one physical observation after certifying its coordinates")
    parser.add_argument("--path-state", choices=("columns", "constraints"), default="columns",
                        help="experimental exact state representation for the local path solver")
    parser.add_argument("--audit-search-cost", action="store_true",
                        help="record timing and work observed in completed boundary fits")
    parser.add_argument("--early-contexts", action="store_true",
                        help="probe alternate contexts at paired growth frontiers")
    parser.add_argument("--early-reuse-index", action="store_true",
                        help="use the original raw index with a physical-ID mask for each context probe")
    parser.add_argument("--group-identical-neighbors", action="store_true",
                        help="index exact ordered pair and quality groups while retaining each physical ID")
    args = parser.parse_args()
    if (min(args.max_pairs, args.seeds, args.growth_budget, args.seed_screen_budget) < 1 or args.length < 38
            or args.minimum_seed_starts < 0):
        parser.error("positive budgets and read length of at least 38 are required")
    if args.trim_151 and args.length != 150:
        parser.error("--trim-151 requires --length 150")
    if args.reference and args.insert_calibration:
        parser.error("use either a chromosome reference or a mapped-pair calibration")
    if args.early_contexts and (args.detached_seeds or not args.seed_is_observation):
        parser.error("--early-contexts requires --seed-is-observation with a directly framed seed")
    if args.early_reuse_index and not args.early_contexts:
        parser.error("--early-reuse-index requires --early-contexts")
    calibrated_insert = json.loads(args.insert_calibration.read_text()) if args.insert_calibration else None
    seed_ids = frozenset(args.seed_ids.read_text().split()) if args.seed_ids else None
    if args.seed_ids and not seed_ids:
        parser.error("provide at least one observed seed ID")
    output = run(args.r1, args.r2, max_pairs=args.max_pairs, seeds=len(seed_ids) if seed_ids else args.seeds,
                 reference=args.reference, length=args.length, trim_151=args.trim_151,
                 growth_budget=args.growth_budget, audit_quality=args.audit_quality,
                 insert_calibration=calibrated_insert, minimum_seed_starts=args.minimum_seed_starts,
                 seed_screen_budget=args.seed_screen_budget, seed_ids=seed_ids,
                 detached_seeds=args.detached_seeds, rooted_seed_fallback=args.rooted_seed_fallback,
                 seed_is_observation=args.seed_is_observation, path_state=args.path_state,
                 audit_search_cost=args.audit_search_cost, early_contexts=args.early_contexts,
                 early_reuse_index=args.early_reuse_index, group_identical_neighbors=args.group_identical_neighbors)
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
