"""Independent physical PE150 controls for screened directed junctions and offsets."""

import argparse
import json
from collections import Counter
from itertools import product
from pathlib import Path

from pilot import reverse_complement
from scripts import fragment_shape_search_controls as controls
from scripts import fragment_whole_scaling as m4
from scripts.fragment_whole_index import WholeIndex
from scripts.fragment_whole_runstate import digest, pack

PROTOCOL = "43a400bdf3503596f2c1f1a4205f26483e3dcccca672a5ff04e65f5767fefa92"
CASES = ("no_alt_crossing", "two_alt_crossings")


def panel(case):
    if case not in CASES:
        raise ValueError(case)
    template = m4.fixture("no_phase_bridge").templates[0]
    haps = tuple(template[:140] + base + template[141:301] + base + template[302:] for base in "AG")
    seeds = ("seed", m4.visible_id("corridor_seed_two"))
    rows = [m4.Source(seeds[0], 0, 110, 190), m4.Source(seeds[1], 0, 115, 195)]
    for i, (x, y) in enumerate(((40, 100), (50, 105), (200, 280), (205, 285))):
        rows.extend(m4.Source(m4.visible_id(f"flank_{i}_{t}"), t, x, y) for t in (0, 1))
    if case == CASES[1]:
        rows.extend(
            m4.Source(m4.visible_id(f"corridor_bridge_{i}"), 1, x, y)
            for i, (x, y) in enumerate(((120, 205), (125, 210)))
        )
    return m4.Fixture(haps, rows, [1] * len(rows), seeds, (140, 301))


def literal_status(arms, j, exposed):
    core = dict(enumerate(j.core, j.start))
    left, right, touched = set(), set(), False
    for start, sequence in arms:
        raw = dict(enumerate(sequence, start))
        observed = raw.keys() & core.keys()
        if any(raw[k] != core[k] for k in observed):
            continue
        touched |= len(observed) >= 38
        lo, hi = j.start - 1, j.start + len(core)
        if lo in raw and lo + 1 in observed:
            left.add(raw[lo])
        if hi in raw and hi - 1 in observed:
            right.add(raw[hi])
    if touched and left and right and (left - {j.entry} or right - {j.exit}):
        return "different_route"
    return "trunk" if exposed else "shared_only"


def known_corridor(p, ix, gate):
    from scripts.fragment_shared_atlas import SharedAtlas
    from scripts.fragment_trunk_links import Junction, route_status

    j = Junction(141, p.templates[0][141:301], "A", "A")
    cases = []
    for src, row in m4.rows_for(p):
        arms = ((src.first, row.r1), (src.second, reverse_complement(row.r2)))
        cases.append((row.pair_id, arms))
    # Both flanks are present and different; a sequenced core disagreement in each arm
    # stops them supplying either valid boundary. This receipt has no physical owner.
    variant = p.templates[1]

    def disagree(arm, k):
        return arm[:k] + next(b for b in "ACGT" if b != arm[k]) + arm[k + 1 :]

    cases.append(
        (
            "diagnostic_core_mismatch",
            ((120, disagree(variant[120:270], 40)), (205, disagree(variant[205:355], 20))),
        )
    )
    atlas = SharedAtlas(ix, shape_pruning=gate)
    result = []
    with atlas.activate():
        for name, arms in cases:
            for exposed in (False, True):
                before = atlas.snapshot()
                predicted = route_status(arms, (j,), exposed)
                expected = literal_status(arms, j, exposed)
                result.append(
                    {
                        "name": name,
                        "exposed": exposed,
                        "predicted": predicted,
                        "expected": expected,
                        "counters": atlas.delta(before)["counters"],
                    }
                )
    return {
        "decisions": result,
        "counts": atlas.snapshot()["counters"],
        "success": all(r["predicted"] == r["expected"] for r in result),
    }


def literal_offsets(a, b, minimum):
    result = []
    for d in range(minimum - len(b), len(a) - minimum + 1):
        observed = [(a[i], b[i - d]) for i in range(max(0, d), min(len(a), d + len(b)))]
        if len(observed) >= minimum and all(x == y for x, y in observed):
            result.append(d)
    return result


def exhaustive_offsets(ix, sample):
    from scripts.fragment_seed_geometry import matching_offsets
    from scripts.fragment_shared_atlas import SharedAtlas

    words = ["".join(p) for n in range(1, 5) for p in product("AC", repeat=n)]
    long = {"A" * 150, "AC" * 75, "CA" * 75}
    for _, row in list(m4.rows_for(sample))[:2]:
        long.update((row.r1, row.r2, reverse_complement(row.r1), reverse_complement(row.r2)))
    queries = [(a, b, k) for a, b in product(words, repeat=2) for k in range(6)]
    queries += [
        (a, b, k) for a, b in product(sorted(long), repeat=2) for k in (0, 25, 38, 148, 150, 151)
    ]
    truth = [literal_offsets(*q) for q in queries]
    modes = {}
    for gate in (False, True):
        atlas = SharedAtlas(ix, shape_pruning=gate)
        with atlas.activate():
            answers = [list(matching_offsets(*q)) for q in queries]
        modes["on" if gate else "off"] = {
            "matches": sum(a == e for a, e in zip(answers, truth, strict=True)),
            "sha256": controls.fingerprint(answers),
            "counts": atlas.snapshot()["counters"],
        }
    return {
        "queries": len(queries),
        "placements": sum(map(len, truth)),
        "modes": modes,
        "success": all(r["matches"] == len(truth) for r in modes.values()),
    }


def source_hashes():
    return {**controls.implementation(), Path(__file__).name: digest(Path(__file__))}


def contacts(node):
    if isinstance(node, dict):
        if "core" in node and "observations" in node:
            yield node
        for item in node.values():
            yield from contacts(item)
    if isinstance(node, (list, tuple)):
        for item in node:
            yield from contacts(item)


def main():
    from scripts.fragment_whole_inference import iter_physical_ids

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("materials", "qualify"))
    parser.add_argument("--run-id", default="qualification-v1")
    parser.add_argument("--output", type=Path, default=controls.OUTPUT / "corridor-supplement")
    parser.add_argument("--cutadapt")
    args = parser.parse_args()
    if digest(args.output / "protocol.md") != PROTOCOL:
        raise ValueError("Corridor supplement changed")
    dest = args.output / ("materials" if args.action == "materials" else args.run_id)
    dest.mkdir()
    if args.action == "materials":
        for c in CASES:
            controls.write_material(c, dest, args.cutadapt, panel(c))
        return
    frozen = source_hashes()
    summaries = {}
    for c in CASES:
        p = panel(c)
        folder = args.output / "materials" / c
        meta = json.loads((folder / "material.json").read_bytes())
        if meta["input_sha256"] != digest(folder / "index-v2" / "manifest.json"):
            raise ValueError("Input drift")
        local = dest / c
        local.mkdir()
        modes = {}
        with WholeIndex(folder / "index-v2") as ix:
            if c == CASES[0]:
                offsets = exhaustive_offsets(ix, p)
                m4.save(dest / "literal-offsets.json", offsets)
            for gate in (False, True):
                label = "on" if gate else "off"
                run = controls.run_mode(ix, p.seeds, gate)
                pack(local / (label + ".json.gz"), run)
                counts = Counter()
                for step in run["steps"]:
                    counts.update(step["atlas"]["counters"])
                j = run["joint"]
                phases = [
                    {
                        "sites": ph["sites"],
                        "allowed": controls.actual_paths(ph),
                        "physical_bridges": ph["physical_bridge_count"],
                        "owner_ids": sorted(iter_physical_ids(ix, ph["physical_bridges"])),
                    }
                    for a in j.get("allocations", ())
                    for ph in a["phases"]
                ]
                raw = controls.phase_truth(p, p.sites)
                found = [
                    sum(item["core"] == p.templates[0][141:301] for item in contacts(t["window"]))
                    for t in run["tasks"]
                ]
                left_names = {
                    s.name for s in p.sources if s.template == 1 and s.second + 149 < p.sites[-1]
                }
                modes[label] = {
                    "scientific_sha256": controls.science_hash(run),
                    "junction_matches": found,
                    "left_flank_G": [
                        {
                            "candidates": sorted(
                                name
                                for group in t["window"]["candidates"]
                                for name in group["ids"]
                                if name in left_names
                            ),
                            "supported": sorted(
                                name
                                for group in t["window"]["supported"]
                                for name in group["ids"]
                                if name in left_names
                            ),
                        }
                        for t in run["tasks"]
                    ],
                    "observed_allele_sites_absolute": [
                        [
                            a["site"] + next(s.first for s in p.sources if s.name == t["seed"])
                            for a in t["window"]["allele_support"]
                        ]
                        for t in run["tasks"]
                    ],
                    "phase_outputs": phases,
                    "joint_status": j["status"],
                    "logical": [
                        s["logical"].get("structural_function_calls")
                        for s in run["steps"]
                        if "logical" in s
                    ],
                    "planted_corridor_phase_matches": any(
                        ph["allowed"] == raw["allowed"]
                        and ph["owner_ids"] == sorted(raw["bridge_ids"])
                        and ph["physical_bridges"] == len(raw["bridge_ids"])
                        for ph in phases
                    ),
                    "counts": {
                        k: v for k, v in counts.items() if k.startswith("shape.") or "filter." in k
                    },
                    "known_corridor": known_corridor(p, ix, gate),
                }
        on, off = modes["on"], modes["off"]
        direct = on["known_corridor"]
        cn = direct["counts"]
        passes = (
            all(m["known_corridor"]["success"] for m in modes.values())
            and on["scientific_sha256"] == off["scientific_sha256"]
            and on["logical"] == off["logical"]
            and cn.get("shape.route_junctions_raw_verified", 0) > 0
            and cn.get("shape.route_junctions_excluded_by_flanks", 0) > 0
        )
        native = on["counts"]
        native_filter = (
            on["junction_matches"] == [1, 1]
            and native.get("shape.route_junctions_excluded_by_flanks", 0) > 0
            and (
                native.get("shape.route_junctions_raw_verified", 0) == 0
                if c == CASES[0]
                else native.get("shape.route_junctions_raw_verified", 0) > 0
                and on["planted_corridor_phase_matches"]
            )
        )
        summaries[c] = {
            "modes": modes,
            "raw_phase_truth": raw,
            "direct_gate_and_equality_pass": passes,
            "end_to_end_shape_search_pass": native_filter,
            "planted_phase_reported": on["planted_corridor_phase_matches"],
        }
        m4.save(local / "receipt.json", summaries[c])
    if frozen != source_hashes():
        raise RuntimeError("Source drift")
    result = {
        "sources": frozen,
        "preregistration_sha256": PROTOCOL,
        "cases": summaries,
        "offsets": offsets,
        "all_planted_phases_reported": all(c["planted_phase_reported"] for c in summaries.values()),
        "end_to_end_shape_search_pass": all(
            c["end_to_end_shape_search_pass"] for c in summaries.values()
        ),
        "unit_and_preservation_pass": offsets["success"]
        and all(c["direct_gate_and_equality_pass"] for c in summaries.values()),
    }
    m4.save(dest / "summary.json", result)
    print(
        json.dumps(
            {
                "success": result["unit_and_preservation_pass"],
                "offsets": offsets["queries"],
                "end_to_end_planted_corridor": {
                    k: v["modes"]["on"]["junction_matches"] for k, v in summaries.items()
                },
            }
        )
    )
    if not (result["unit_and_preservation_pass"] and result["end_to_end_shape_search_pass"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
