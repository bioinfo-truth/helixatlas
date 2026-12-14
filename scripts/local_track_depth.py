"""Compare raw and grouped local read joins on random synthetic strings."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass, field
from hashlib import sha256
from itertools import islice
import json
from math import log1p
import platform
from random import Random
import resource
import subprocess
import sys
from time import perf_counter

from pilot import reverse_complement
from scripts.multiview_path_growth import (
    INTERVAL,
    KMER,
    LENGTH,
    MIN_OVERLAP,
    Observation,
    PairObservation,
    SymbolicBridge,
    Witness,
    canonical_observations,
    two_independent,
)

ALPHABET = "ACGT"
LEFT, RIGHT = INTERVAL
FIRST_STARTS = range(RIGHT - LENGTH)
NEXT_START = max(LEFT + 1, RIGHT - LENGTH)
SEED_IDENTITY_PERCENT = 85
ANCHOR_STRIDE = 5
CHECK_LIMIT = 2_000_000
DEPTHS = (2_000, 20_000, 200_000)
SEEDS = (9201, 9202, 9203)
PILOT_SEEDS = (9101, 9102, 9103)
MODES = ("clean", "jitter", "substitution")
CONTROLS = ("gap", "replay")
METHODS = ("raw", "grouped")


@dataclass(frozen=True, order=True)
class Track:
    offset: int
    bases: str


@dataclass
class Solution:
    first: dict[Track, set[int]] = field(default_factory=lambda: defaultdict(set))
    second: dict[Track, set[int]] = field(default_factory=lambda: defaultdict(set))
    paths: dict[str, set[tuple[Track, Track]]] = field(default_factory=lambda: defaultdict(set))
    seed_checks: int = 0
    overlap_checks: int = 0
    exhausted: bool = False


def substitute(sequence, rng):
    """Apply independent 0.5% substitutions by skipping to each next error."""
    bases = list(sequence)
    position = -1
    while True:
        position += 1 + int(log1p(-rng.random()) / log1p(-0.005))
        if position >= len(bases):
            return "".join(bases)
        bases[position] = rng.choice(ALPHABET.replace(bases[position], ""))


def make_case(seed, depth, mode):
    rng = Random(seed)
    main = "".join(rng.choices(ALPHABET, k=460))
    alternate = list(main)
    for position in (126, 134, 174, 182):
        alternate[position] = rng.choice(ALPHABET.replace(main[position], ""))
    alternate = "".join(alternate)
    pair = PairObservation("seed", main[:LENGTH], reverse_complement(main[300:450]))
    starts_a = (48, 54, 60) if mode == "clean" else tuple(range(44, 66))
    starts_b = (154, 159, 164) if mode == "clean" else tuple(range(148, 170))
    if mode == "gap":
        starts_b = tuple(range(212, 222))

    def windows(template, starts):
        return tuple(template[start:start + LENGTH] for start in starts)

    template = main if mode == "replay" else alternate
    low_depth = [rng.choice(windows(template, starts)) for starts in (starts_a, starts_b) for _ in range(16)]
    if mode == "substitution":
        low_depth = [substitute(sequence, rng) for sequence in low_depth]
    truth = {"main": main[LEFT:RIGHT]}
    if mode != "replay":
        truth["alternate"] = alternate[LEFT:RIGHT]
    else:
        # The first read can connect to the main suffix, but comes from one molecule.
        low_depth[0] = alternate[48:160] + main[160:48 + LENGTH]

    backgrounds = ["".join(rng.choices(ALPHABET, k=LENGTH)) for _ in range(24)]
    source = [*low_depth, *backgrounds]
    tracks = (windows(main, starts_a), windows(main, starts_b), windows(main, range(15)))
    for i in range(depth):
        sequence = rng.choice(tracks[0 if i % 10 < 4 else 1 if i % 10 < 8 else 2])
        source.append(substitute(sequence, rng) if mode == "substitution" else sequence)
    observations = [Observation(i, sequence) for i, sequence in enumerate(source)]
    if mode == "replay":
        observations.extend([observations[0]] * 31)
    return pair, observations, truth


class LocalIndex:
    def __init__(self, seed_read, observations):
        self.reads = canonical_observations(observations)
        self.seed_anchors = defaultdict(list)
        self.tail_prefixes = defaultdict(list)
        for offset in range(len(seed_read) - KMER + 1):
            self.seed_anchors[seed_read[offset:offset + KMER]].append(offset)
        for row in self.reads:
            self.tail_prefixes[row.read[:MIN_OVERLAP]].append(row)

    def starts(self, sequence):
        return {
            seed_position - read_position
            for read_position in range(0, LENGTH - KMER + 1, ANCHOR_STRIDE)
            for seed_position in self.seed_anchors.get(sequence[read_position:read_position + KMER], ())
            if seed_position - read_position in FIRST_STARTS
        }


def seed_identity(seed_read, sequence, start):
    suffix = seed_read[start:]
    matching = sum(base == other for base, other in zip(suffix, sequence))
    return matching * 100 >= len(suffix) * SEED_IDENTITY_PERCENT


def recruit(seed_read, index, grouped, result):
    if grouped:
        sequence_groups = defaultdict(list)
        for row in index.reads:
            sequence_groups[row.read].append(row.molecule_id)
        units = sequence_groups.items()
    else:
        units = ((row.read, (row.molecule_id,)) for row in index.reads)
    for sequence, members in units:
        for start in index.starts(sequence):
            result.seed_checks += 1
            if seed_identity(seed_read, sequence, start):
                result.first[Track(start, sequence[LEFT - start:])].update(members)


def group_tails(rows, span):
    tracks = defaultdict(list)
    for row in rows:
        tracks[row.read[:span]].append(row.molecule_id)
    return tracks


def join(index, grouped, result, limit):
    tail_cache = {}
    for left, left_members in result.first.items():
        stop = left.offset + LENGTH
        first_units = (left_members,) if grouped else ((molecule,) for molecule in left_members)
        for first in first_units:
            for start in range(NEXT_START, stop - MIN_OVERLAP + 1):
                suffix = left.bases[start - LEFT:]
                prefix = suffix[:MIN_OVERLAP]
                rows = index.tail_prefixes.get(prefix)
                if not rows:
                    continue
                span = RIGHT - start
                if grouped:
                    cache_key = (prefix, span)
                    if cache_key not in tail_cache:
                        tail_cache[cache_key] = group_tails(rows, span)
                    units = tail_cache[cache_key].items()
                else:
                    units = ((row.read[:span], (row.molecule_id,)) for row in rows)
                for bases, second in units:
                    if result.overlap_checks == limit:
                        result.exhausted = True
                        result.first.clear()
                        result.second.clear()
                        result.paths.clear()
                        return
                    result.overlap_checks += 1
                    if not bases.startswith(suffix):
                        continue
                    right = Track(start, bases)
                    if grouped:
                        if right not in result.second:
                            result.second[right].update(second)
                    else:
                        result.second[right].add(second[0])
                    if len(first) == len(second) == 1 and next(iter(first)) == second[0]:
                        continue
                    path = left.bases + bases[len(suffix):]
                    result.paths[path].add((left, right))


def families(result, path):
    for left, right in sorted(result.paths[path]):
        yield left, right, result.first[left], result.second[right]


def witnesses(result, path, compact=False):
    for left, right, first, second in families(result, path):
        # A disjoint witness pair uses four IDs. Any outside representative
        # can be replaced by one of four IDs without colliding with the other three.
        if compact:
            first = tuple(islice(first, 4))
            second = tuple(islice(second, 4))
        for a in first:
            for b in second:
                if a != b:
                    yield Witness(a, left.offset, b, right.offset)


def independent(result, path):
    edges = witnesses(result, path, compact=True)
    root = next(edges, None)
    if root is None:
        return ()
    around = {molecule: {} for molecule in sorted(root.molecules)}
    for edge in edges:
        hit = edge.molecules & root.molecules
        if not hit:
            return root, edge
        if len(hit) == 1:
            endpoint = next(iter(hit))
            other = next(iter(edge.molecules - hit))
            if len(around[endpoint]) < 2:
                around[endpoint][other] = edge
    a, b = around.values()
    for other_a, first in a.items():
        for other_b, second in b.items():
            if other_a != other_b:
                return first, second
    return ()


def exhaustive(seed_read, observations):
    """Independent small oracle over every permitted coordinate and molecule pair."""
    rows = canonical_observations(observations)
    left_tracks = defaultdict(set)
    paths = defaultdict(set)
    for a in rows:
        for start in FIRST_STARTS:
            if not seed_identity(seed_read, a.read, start):
                continue
            a_end = start + LENGTH
            piece = a.read[LEFT - start:]
            left_tracks[Track(start, piece)].add(a.molecule_id)
            for b in rows:
                if a.molecule_id == b.molecule_id:
                    continue
                for next_start in range(NEXT_START, a_end - MIN_OVERLAP + 1):
                    overlap = a_end - next_start
                    if a.read[-overlap:] == b.read[:overlap]:
                        sequence = piece + b.read[overlap:RIGHT - next_start]
                        paths[sequence].add(Witness(a.molecule_id, start, b.molecule_id, next_start))
    return left_tracks, paths


def oracle_controls():
    cases = {}
    for seed in PILOT_SEEDS:
        for mode in (*MODES, *CONTROLS):
            pair, rows, _ = make_case(seed, 20, mode)
            cases[f"{seed}_{mode}"] = (pair.r1, rows)
    periodic = "ACGT" * (LENGTH // 4 + 1)
    cases["multiple_offsets"] = (periodic[:LENGTH], [
        Observation(i, periodic[i:i + LENGTH]) for i in (0, 1, 2)
    ] + [Observation(i, periodic[:LENGTH]) for i in (3, 4)])
    audited = {}
    for name, (seed, rows) in cases.items():
        expected_left, expected = exhaustive(seed, rows)
        index = LocalIndex(seed, rows)
        for method in METHODS:
            result = Solution()
            recruit(seed, index, method == "grouped", result)
            join(index, method == "grouped", result, CHECK_LIMIT)
            assert not result.exhausted, (name, method)
            assert result.first == expected_left, (name, method, "placements")
            assert {path: set(witnesses(result, path)) for path in result.paths} == expected, (
                name, method, "paths or witness provenance"
            )
            assert {path: bool(independent(result, path)) for path in result.paths} == {
                path: bool(two_independent(rows)) for path, rows in expected.items()
            }, (name, method, "independent witnesses")
        audited[name] = {"paths": len(expected), "first_tracks": len(expected_left),
                         "witnesses": sum(map(len, expected.values()))}
    seed, rows = cases[f"{PILOT_SEEDS[0]}_replay"]
    assert exhaustive(seed, rows) == exhaustive(seed, rows[:-31])
    index = LocalIndex(seed, rows)
    result = Solution()
    recruit(seed, index, True, result)
    join(index, True, result, 1)
    assert result.exhausted and not (result.paths or result.first or result.second)
    return audited


def audit_result(result, truth):
    if result.exhausted:
        return {"status": "resource_unresolved"}
    report = {
        "status": "paths_observed" if result.paths else "coverage_unresolved",
        "first_tracks": len(result.first),
        "second_tracks": len(result.second),
        "paths": len(result.paths),
        "links": sum(map(len, result.paths.values())),
    }
    replicated = {path: independent(result, path) for path in sorted(result.paths)}
    report["truth_paths"] = {
        label: {"proposed": path in result.paths, "replicated": bool(replicated.get(path)),
                "independent_witnesses": [
                    [row.first_molecule, row.first_offset, row.next_molecule, row.next_offset]
                    for row in replicated.get(path, ())
                ]}
        for label, path in truth.items()
    }
    report["other_paths"] = len(result.paths.keys() - set(truth.values()))
    report["replicated_other_paths"] = sum(
        bool(replicated[path]) for path in result.paths.keys() - set(truth.values())
    )
    digest = sha256()
    for tracks in (result.first, result.second):
        for track, members in sorted(tracks.items()):
            digest.update(repr((track, sorted(members))).encode())
        digest.update(b"\0")
    for path, links in sorted(result.paths.items()):
        digest.update(repr((path, sorted(links))).encode())
    report["evidence_sha256"] = digest.hexdigest()
    return report


def profile(seed, depth, mode, method):
    pair, observations, truth = make_case(seed, depth, mode)
    bridge = SymbolicBridge(pair.r1[-KMER:], reverse_complement(pair.r2)[:KMER])
    rss_before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    start = perf_counter()
    index = LocalIndex(pair.r1, observations)
    indexed = perf_counter()
    result = Solution()
    recruit(pair.r1, index, method == "grouped", result)
    anchored = perf_counter()
    join(index, method == "grouped", result, CHECK_LIMIT)
    joined = perf_counter()
    report = audit_result(result, truth)
    finished = perf_counter()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_unit = 1 if sys.platform == "darwin" else 1024
    return {
        "seed": seed, "depth": depth, "mode": mode, "method": method,
        "supporting_molecules": len(index.reads),
        "replayed_rows": len(observations) - len(index.reads),
        "seed_bridge": bridge.sequence,
        "seed_checks": result.seed_checks,
        "overlap_checks": result.overlap_checks,
        "index_seconds": indexed - start,
        "anchor_seconds": anchored - indexed,
        "join_seconds": joined - anchored,
        "audit_seconds": finished - joined,
        "total_seconds": finished - start,
        "setup_peak_rss_bytes": rss_before * rss_unit,
        "peak_rss_bytes": rss * rss_unit,
        **report,
    }


def run():
    cases = [(seed, depth, mode) for seed in SEEDS for depth in DEPTHS for mode in MODES]
    cases.extend((seed, DEPTHS[0], mode) for seed in SEEDS for mode in CONTROLS)
    panels = []
    for seed, depth, mode in cases:
        panel = {}
        # Alternate process order while keeping fixtures identical between the arms.
        reverse_order = (seed + depth + (*MODES, *CONTROLS).index(mode)) % 2
        methods = METHODS[::-1] if reverse_order else METHODS
        for method in methods:
            command = [sys.executable, "-m", "scripts.local_track_depth", "--case",
                       str(seed), str(depth), mode, method]
            panel[method] = json.loads(subprocess.check_output(command, text=True))
        raw, grouped = (panel[method] for method in METHODS)
        if "evidence_sha256" in raw and "evidence_sha256" in grouped:
            assert raw["evidence_sha256"] == grouped["evidence_sha256"], (seed, depth, mode)
        print(f"{seed} {mode} {depth}: {raw['status']} / {grouped['status']}", file=sys.stderr, flush=True)
        panels.append(panel)
    return {
        "environment": {"system": platform.platform(), "python": platform.python_version()},
        "check_limit": CHECK_LIMIT, "interval": INTERVAL, "min_observed_overlap": MIN_OVERLAP,
        "oracle_controls": oracle_controls(), "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    unit = parser.add_mutually_exclusive_group()
    unit.add_argument("--oracle", action="store_true")
    unit.add_argument("--case", nargs=4, metavar=("SEED", "DEPTH", "MODE", "METHOD"))
    options = parser.parse_args()
    if options.case:
        seed, depth, mode, method = options.case
        if mode not in (*MODES, *CONTROLS) or method not in METHODS:
            parser.error("unsupported case mode or method")
        report = profile(int(seed), int(depth), mode, method)
    elif options.oracle:
        report = oracle_controls()
    else:
        report = run()
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
