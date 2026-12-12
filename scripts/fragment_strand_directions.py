"""Estimate incoming and outgoing tangents from ordered k-mer point clouds."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import numpy as np

from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_raster import strands
from scripts.fragment_real_fastq import seed_offset
from scripts.fragment_seed_geometry import admissible_insert
from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage3_branch_validation import load_ready
from scripts.fragment_strand_shape import local_words, window_groups, words
from scripts.fragment_strand_shape_validation import CASES, fixture
from scripts.fragment_shared_atlas import directed_tangent


K, REACH = 38, 8
TRIPLE = {"".join(triple): i for i, triple in enumerate(product("ACGT", repeat=3))}
VIEWS = tuple(np.random.default_rng(4211 + i).choice((-1., 1.), size=(64, n))
              for i, n in enumerate((16, 32, 48)))
VIEW_FINGERPRINT = sha256(b''.join(v.tobytes() for v in VIEWS)).hexdigest()


@lru_cache(maxsize=32768)
def direction(word, flank, left):
    """Least-squares slope through the center of each projected trajectory."""
    return directed_tangent(word,flank,left,VIEWS,TRIPLE,REACH,K,VIEW_FINGERPRINT)


def compare(word, a, b, left):
    va, vb = direction(word, a, left), direction(word, b, left)
    if any(x is None for x in (*va, *vb)):
        return "unresolved"
    angles = [float(x @ y) >= 0.85 for x, y in zip(va, vb, strict=True)]
    if all(angles):
        return "aligned"
    return "disagreement" if any(angles) else "distinct"


def direction_cloud(seed_pair, patch):
    cloud = defaultdict(lambda: defaultdict(set))
    scope = local_words(seed_pair, K)
    for pair in patch:
        for raw in (*pair, *(reverse_complement(raw) for raw in pair)):
            for i, word in enumerate(words(raw, K)):
                if word in scope:
                    end = i + K
                    before = raw[i - REACH:i] if i >= REACH else None
                    after = raw[end:end + REACH] if len(raw) - end >= REACH else None
                    cloud[word][pair].add((before, after))
    states, comparisons = {}, defaultdict(Counter)
    for word, observations in cloud.items():
        tables, branching = [], []
        for side in (0, 1):
            contexts = sorted({t[side] for group in observations.values() for t in group if t[side]})
            if len(contexts) * (len(contexts) + 1) // 2 > 40_000:
                tables.append({})
                branching.append("resource_unresolved")
                continue
            table = {(a, b): compare(word, a, b, side == 0) for a, b in combinations(contexts, 2)}
            has_branch = "distinct" in table.values()
            table.update({(a, a): compare(word, a, a, side == 0) for a in contexts})
            tables.append(table)
            branching.append("multiple" if has_branch else "no_separation_observed")
        states[word] = branching
        for pair, contexts in observations.items():
            rel = set()
            for a, b in product(observations.get(seed_pair, ()), contexts):
                sides = [table.get(tuple(sorted((x, y))), "unresolved") if x and y else "unresolved"
                         for table, x, y in zip(tables, a, b, strict=True)]
                rel.add("/".join(sides))
            # One count per central state; alternatives in repeated states stay together.
            comparisons[pair]["|".join(sorted(rel))] += 1
    return states, comparisons


def aligned_placements(seed, patch, states, config):
    """Register aligned incoming/outgoing trajectories only after recognizing the state cloud."""
    pair = seed.r1, seed.r2
    offset = seed_offset(seed, K)
    index = defaultdict(list)
    for start, raw in zip((0, offset), strands(pair), strict=True):
        for at in range(REACH, len(raw) - K - REACH + 1):
            word = raw[at:at + K]
            if word in states:
                index[word].append((start + at, raw[at - REACH:at], raw[at + K:at + K + REACH]))
    choices = defaultdict(set)
    for group, owners in patch.items():
        for swapped in (False, True):
            arms = strands(group[::-1] if swapped else group)
            starts = (set(), set())
            for mate, raw in enumerate(arms):
                for at in range(REACH, len(raw) - K - REACH + 1):
                    word = raw[at:at + K]
                    for coord, before, after in index.get(word, ()):
                        pos = coord - at
                        if not config.minimum_start <= pos <= config.maximum_start or pos in starts[mate]:
                            continue
                        if (compare(word, before, raw[at - REACH:at], True) == "aligned"
                                and compare(word, after, raw[at + K:at + K + REACH], False) == "aligned"):
                            starts[mate].add(pos)
            for a, b in product(*starts):
                if a <= b and admissible_insert(config, b - a + len(arms[1])) and agrees(*arms, b - a, 0):
                    for owner in owners:
                        if owner != seed.pair_id:
                            choices[owner].add(((a, b), swapped))
    return {name: sorted(locations) for name, locations in sorted(choices.items())}


def ideal():
    seed, rows, core = fixture(2, linked=True, extra_links=1)
    pair = seed.r1, seed.r2
    patches, _ = window_groups({seed.pair_id: pair}, rows, K)
    states, result = direction_cloud(pair, patches[seed.pair_id])
    mid = core[40:40 + K]
    assert states[mid] == ["no_separation_observed"] * 2
    assert result[rows[2].r1, rows[2].r2]["aligned/aligned"] > 0
    return {"shared_interior": states[mid], "left_boundary": states[core[:K]],
            "right_boundary": states[core[-K:]], "same_route": result[rows[2].r1, rows[2].r2],
            "other_route": result[rows[1].r1, rows[1].r2]}


def run(stage, output, register=False):
    wave = stage / "validation/fragment_stage3_branch_acceptance/wave2"
    for case in CASES:
        frozen = read_json(wave / f"{case}.clean_freeze.json")
        paths = [Path(f) for f in frozen["files"]]
        assert all(sha(f) == frozen["file_sha256"][str(f)] for f in paths)
        rows = load_ready(paths)
        wanted = {row["seed"] for row in frozen["seeds"]}
        roots = {r.pair_id: r for r in rows if r.pair_id in wanted}
        seeds = {name: (r.r1, r.r2) for name, r in roots.items()}
        patches, _ = window_groups(seeds, rows, K)
        windows = []
        for name, pair in sorted(seeds.items()):
            states, result = direction_cloud(pair, patches[name])
            if register:
                root = roots[name]
                placements = aligned_placements(root, patches[name], states, GrowthConfig(**frozen["geometry"]))
                windows.append({"seed": name, "seed_insert": seed_offset(root, K) + 150,
                                "work": {"observed_states": len(states)}, "placements": placements})
                continue
            windows.append({"seed": name, "state_modes": dict(Counter("/".join(x) for x in states.values())),
                            "relations": {owner: relation for group, relation in result.items()
                                          for owner in patches[name][group] if owner != name}})
        suffix = "shape" if register else "directions"
        write_json(output / f"{case}.{suffix}.json", {"windows": windows})
    if not register:
        write_json(output / "ideal_directions.json", ideal())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=Path)
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--register", action="store_true", help="extend open mates and verify paired placements")
    mode.add_argument("--direct-only", action="store_true", help="replay the original direct tangent proposals")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    if args.register:
        from scripts.fragment_trunk_validation import replay

        wave = args.stage / "validation/fragment_stage3_branch_acceptance/wave2"
        for case in CASES:
            replay(wave, args.output, case)
    else:
        run(args.stage, args.output, args.direct_only)
