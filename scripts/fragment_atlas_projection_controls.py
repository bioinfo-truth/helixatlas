"""Compare the observed two-view image with known PE150 coordinates and alleles."""

from __future__ import annotations

import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import numpy as np

from pilot import reverse_complement
from scripts import fragment_whole_scaling as m4
from scripts.fragment_atlas_controls import DEFAULT_M4, DEFAULT_OUTPUT, fingerprint
from scripts.fragment_atlas_projection import WIDTH, Navigation, ProjectedIndex, build_projection

PROTOCOL = "d5644044d141adfe7db9079bb3953ba1fe629726369552d4a08ac48f5685582f"
MASK = (1 << 32) - 1


def hash_word(word, view):
    val = 0
    for b in word:
        val = val * 4 + "ACGT".index(b)
    if view:
        val ^= 0x9E3779B9
    val ^= val >> 16
    val = (val * 0x7FEB352D) & MASK
    val ^= val >> 15
    val = (val * 0x846CA68B) & MASK
    return val ^ (val >> 16)


@lru_cache(maxsize=4096)
def marks(read, view):
    """Independent string implementation; retain the actual oriented 15-mer behind each port."""
    rc = reverse_complement(read)
    flipped = rc < read
    oriented = min(read, rc)
    arms = []
    for offset in (0, 50, 100):
        choices = []
        for i in range(offset, offset + 36):
            word = oriented[i : i + 15]
            backwards = reverse_complement(word)
            canonical = min(word, backwards)
            rank = hash_word(canonical, view)
            choices.append((rank, i, canonical, word > backwards))
        rank, _, word, reverse = min(choices)
        strand = int(reverse) ^ int(flipped)
        arms.append((((rank & 511) << 1) | strand, word, strand))
    return tuple(reversed(arms)) if flipped else tuple(arms)


def read_signature(read, view):
    return tuple(r[0] for r in marks(read, view))


def tile(first, second):
    code = WIDTH * first + second
    return min(code, code ^ (WIDTH + 1))


def projected(read_pair):
    return tuple(tuple(read_signature(raw, v) for raw in read_pair) for v in (0, 1))


def corrected_pair(panel, src, site):
    reference = panel.templates[src.template]
    other = panel.templates[1 - src.template]
    if reference[site] == other[site]:
        raise ValueError("Nonvariant site")
    edited = reference[:site] + other[site] + reference[site + 1 :]
    obs = m4.paired(edited, src.name, (src.first, src.second))
    return obs.r1, obs.r2


def word_sensitive(pair, altered, view):
    return any(
        [(word, strand) for _, word, strand in marks(raw, view)]
        != [(word, strand) for _, word, strand in marks(changed, view)]
        for raw, changed in zip(pair, altered, strict=True)
    )


def minimum_word(pair):
    return min(
        raw[i : i + 38]
        for sequence in pair
        for raw in (sequence, reverse_complement(sequence))
        for i in range(len(raw) - 37)
    )


def allele_effect(panel, src, pair, site):
    changed = corrected_pair(panel, src, site)
    before, after = projected(pair), projected(changed)
    views = [before[v] != after[v] for v in (0, 1)]
    centers = [
        tile(before[0][m][1], before[1][m][1]) != tile(after[0][m][1], after[1][m][1]) for m in (0, 1)
    ]
    raw_words = [word_sensitive(pair, changed, v) for v in (0, 1)]
    return {
        "source": src.name,
        "template": src.template,
        "starts": [src.first, src.second],
        "site": site,
        "actual": panel.templates[src.template][site],
        "altered": panel.templates[1 - src.template][site],
        "mates_with_changed_base": [m for m in (0, 1) if pair[m] != changed[m]],
        "view_changed": views,
        "center_tile_changed": any(centers),
        "both_views_blind": not any(views),
        "invisible_despite_distinct_word": not any(views) and any(raw_words),
        "changed_38mer_landmark": minimum_word(pair) != minimum_word(changed),
    }


def expected_pixels(p):
    active = set()
    for view in (0, 1):
        l, r = p[view]
        for first, mid, end in (l, r):
            for a, b in ((first, mid), (mid, end), (mid ^ 1, first ^ 1), (end ^ 1, mid ^ 1)):
                active.add((view, 0, WIDTH * a + b))
        for a, b in ((l[1], r[1] ^ 1), (r[1], l[1] ^ 1)):
            active.add((view, 1, WIDTH * a + b))
    return active


def route(ports, mate):
    code = WIDTH * ports[0][mate][1] + ports[1][mate][1]
    key = tile(ports[0][mate][1], ports[1][mate][1])
    backward = code != key
    return key, tuple(
        (view[mate][2] ^ 1, view[mate][0] ^ 1, view[1 - mate][1])
        if backward
        else (view[mate][0], view[mate][2], view[1 - mate][1] ^ 1)
        for view in ports
    )


def paired_routes(routes):
    a, b = routes
    return (
        a[0] == b[0]
        and tuple(v[0] for v in a[1]) == tuple(v[0] for v in b[1])
        and tuple(v[1] for v in a[1]) != tuple(v[1] for v in b[1])
    )


def qsites(src, mate, sites):
    start = (src.first, src.second)[mate]
    return [i for i in sites if start <= i < start + 150]


def observed_pairs(panel, records, nav):
    """Attribute a projected fork only to actually matched same-start, different-source mate pairs."""
    matches = []
    for (a, ga, pa), (b, gb, pb) in combinations(records, 2):
        if a.template == b.template or (a.first, a.second) != (b.first, b.second):
            continue
        before, after = projected(pa), projected(pb)
        for m in (0, 1):
            if pa[m] == pb[m]:
                continue
            left, right = route(before, m), route(after, m)
            changed = [before[v][m] != after[v][m] for v in (0, 1)]
            branch = paired_routes((left, right))
            if branch and not nav.shapes[left[0]]["projected_branch_inputs"]:
                raise ValueError("Independently observed branch absent from native tile")
            matches.append(
                {
                    "left": a.name,
                    "right": b.name,
                    "groups": [ga, gb],
                    "mate": m,
                    "sites": qsites(a, m, panel.sites),
                    "views_distinguish_arms": changed,
                    "same_center_tile": left[0] == right[0],
                    "native_fork_from_matched_sources": branch,
                    "fork_tile": left[0] if branch else None,
                }
            )
    return matches


def tally_effects(entries):
    return {
        "opportunities": len(entries),
        "view_0": sum(e["view_changed"][0] for e in entries),
        "view_1": sum(e["view_changed"][1] for e in entries),
        "union": sum(any(e["view_changed"]) for e in entries),
        "both": sum(all(e["view_changed"]) for e in entries),
        "center": sum(e["center_tile_changed"] for e in entries),
        "invisible": sum(e["both_views_blind"] for e in entries),
        "distinct_15mer_same_ports": sum(e["invisible_despite_distinct_word"] for e in entries),
        "different_38mer_landmark": sum(e["changed_38mer_landmark"] for e in entries),
    }


def measure(index, panel, directory):
    native = build_projection(index, directory)
    nav = Navigation(index, directory)
    landmarks = ProjectedIndex(index, directory)
    records = []
    for src in panel.sources:
        obs = index.get(src.name)
        records.append((src, index.group_for_id(src.name), (obs.r1, obs.r2)))
    members = defaultdict(set)
    for src, g, pair in records:
        ids = nav.context(src.name)
        for m, key in enumerate(ids):
            start, end = nav.shapes[key]["address_range"]
            if 2 * g + m not in nav.members[start:end]:
                raise ValueError("Missing mate address")
            members[g, m].add(key)
    expected_counts = defaultdict(lambda: [0, 0])
    paired_cells = {}
    for g in index.iter_groups():
        pair = index.group_sequences(g)
        ports = projected(pair)
        if np.any(np.array(ports) != nav.ports[g]):
            raise ValueError(f"Independent 15-mer ports disagree with native projector: {g}")
        if landmarks.scheduling_structure(g, pair) != "observed38:" + minimum_word(pair):
            raise ValueError("Exact scheduling 38-mer disagrees with independent scan")
        paired_cells[g] = expected_pixels(ports)
        for k in paired_cells[g]:
            expected_counts[k][0] += 1
            expected_counts[k][1] += index.group_size(g)
    actual = {
        tuple(map(int, loc)): list(map(int, nav.grid[tuple(loc)]))
        for loc in np.argwhere(nav.grid[:, :, :, 0])
    }
    if dict(expected_counts) != actual:
        raise ValueError("Painted group/physical weights differ from raw groups")
    if int(nav.offsets[-1]) != 2 * len(paired_cells) or len(members) != 2 * len(paired_cells):
        raise ValueError("Bad group address denominator")
    effects = [
        allele_effect(panel, s, pair, i)
        for s, _, pair in records
        for i in panel.sites
        if i in qsites(s, 0, panel.sites) or i in qsites(s, 1, panel.sites)
    ]
    pair_audit = observed_pairs(panel, records, nav)
    sensitive = tally_effects(effects)
    shape = {
        k: {key: val for key, val in v.items() if key != "routes"}
        | {
            "routes": [
                {"views": r["views"], "sequence_groups": r["sequence_groups"]} for r in v["routes"]
            ]
        }
        for k, v in nav.shapes.items()
    }
    summary = {
        "groups": len(paired_cells),
        "physical": len(index),
        "raw_ports_addresses_grid_landmarks_verified": True,
        "pixels": len(actual),
        "group_pixel_digest": fingerprint(sorted((k, v[0]) for k, v in actual.items())),
        "physical_pixel_digest": fingerprint(sorted((k, v[1]) for k, v in actual.items())),
        "ports_digest": native["files"]["ports.u16"],
        "shape_without_depth_digest": fingerprint(shape),
        "layers": native["layers"],
        "tiles": len(shape),
        "tiles_with_native_forks": sum(v["projected_branch_inputs"] > 0 for v in shape.values()),
        "native_fork_inputs": sum(v["projected_branch_inputs"] for v in shape.values()),
        "affected_same_start_arm_pairs": len(pair_audit),
        "observed_arm_pairs_distinct_in_any_view": sum(
            any(r["views_distinguish_arms"]) for r in pair_audit
        ),
        "observed_arm_pairs_all_views_collide": sum(
            not any(r["views_distinguish_arms"]) for r in pair_audit
        ),
        "same_start_pairs_with_native_fork": sum(
            r["native_fork_from_matched_sources"] for r in pair_audit
        ),
        "effects": sensitive,
        "effects_by_site": {
            i: tally_effects([r for r in effects if r["site"] == i]) for i in panel.sites
        },
    }
    if panel.sites == (50,):
        trunk = set().union(*(paired_cells[g] for s, g, _ in records if not s.template))
        summary["sparse"] = {
            s.name: {
                "physical": index.group_size(g),
                "tile": nav.context(s.name),
                "pixels": len(paired_cells[g]),
                "pixels_exclusive_of_trunk": len(paired_cells[g] - trunk),
                "both_mate_addresses_return_source": all(members[g, m] for m in (0, 1)),
            }
            for s, g, _ in records
            if s.template == 1
        }
    return {
        "summary": summary,
        "paint_receipt": native,
        "single_base_effects": effects,
        "actual_same_start_pairs": pair_audit,
        "tile_shapes": nav.shapes,
        "physically_weighted_pixels": sorted((k, v[1]) for k, v in actual.items()),
    }


def main():
    from scripts.fragment_whole_index import WholeIndex

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("--input", type=Path, default=DEFAULT_M4)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT / "projection-specificity")
    args = parser.parse_args()
    root = args.output / args.run_id
    root.mkdir()
    if m4.digest(args.output / "preregistration.md") != PROTOCOL:
        raise ValueError("Projection protocol changed")
    source_dir = Path(__file__).resolve().parent

    def digests():
        return {
            p: m4.digest(source_dir / p)
            for p in (
                "fragment_whole_projection.cpp",
                "fragment_atlas_projection.py",
                "fragment_atlas_projection_controls.py",
                "fragment_whole_index.py",
                "fragment_whole_scaling.py",
            )
        }

    code = digests()
    summaries = {}
    structures = {}
    depth = []
    for case in m4.CASES:
        d = root / case
        d.mkdir()
        folder = args.input / case
        with WholeIndex(folder / "index-v2") as index:
            result = measure(index, m4.fixture(case), d)
        result.update(
            code_sha256=code,
            index_manifest_sha256=m4.digest(folder / "index-v2" / "manifest.json"),
            raw_sha256=m4.require_fastq_receipt(folder)["mate_sha256"],
            protocol_sha256=PROTOCOL,
        )
        if code != digests():
            raise RuntimeError("Projection code changed while measuring")
        m4.save(d / "audit.json", result)
        summaries[case] = result["summary"]
        if case.startswith("structure_"):
            structures[case] = {tuple(k): v for k, v in result["physically_weighted_pixels"]}
        if case.startswith("sparse_depth_"):
            depth.append(result)
    keys = ("group_pixel_digest", "ports_digest", "shape_without_depth_digest", "sparse")
    stable = all(all(r["summary"][k] == depth[0]["summary"][k] for k in keys) for r in depth)
    pixels = [{tuple(k): v for k, v in r["physically_weighted_pixels"]} for r in depth]
    changed = [sum(v != pixels[0][k] for k, v in p.items()) for p in pixels]
    successive = {}
    for a, b in (
        ("structure_0", "structure_1"),
        ("structure_1", "structure_2"),
        ("structure_2", "structure_4"),
    ):
        before, after = structures[a], structures[b]
        successive[a + "_to_" + b] = {
            "changed_occupied_pixel_coordinates": len(before.keys() ^ after.keys()),
            "changed_physical_pixel_weights": sum(
                before.get(key, 0) != after.get(key, 0) for key in before.keys() | after.keys()
            ),
            "group_pixel_counts_identical": summaries[a]["group_pixel_digest"]
            == summaries[b]["group_pixel_digest"],
        }
    passed = stable and changed[1] > 0 and changed[2] > 0
    m4.save(
        root / "summary.json",
        {
            "success": passed,
            "depth_structural_pixels_ports_routes_sparse_identical": stable,
            "pixel_weights_changed_vs_20": changed,
            "successive_structure_changes": successive,
            "cases": summaries,
            "code_sha256": code,
            "protocol_sha256": PROTOCOL,
        },
    )
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
