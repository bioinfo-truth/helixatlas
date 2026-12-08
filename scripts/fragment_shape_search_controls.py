"""Independent PE150 controls for shape-constrained search and crossing fragments."""

from __future__ import annotations

import argparse
import gzip
import json
from collections import Counter
from contextlib import ExitStack
from dataclasses import replace
from itertools import combinations, product
from pathlib import Path

from pilot import reverse_complement
from scripts import fragment_whole_scaling as m4
from scripts.fragment_atlas_controls import DEFAULT_M4, fingerprint
from scripts.fragment_atlas_projection import build_projection
from scripts.fragment_whole_index import WholeIndex, build_index
from scripts.fragment_whole_runstate import digest, unpack

OUTPUT = Path("/Volumes/Data/helixatlas_data/shape_search_594_v1/controls")
M4_PROJECTIONS = Path(
    "/Volumes/Data/helixatlas_data/shared_atlas_594_v1/controls/projection-specificity/qualification-final"
)
BLIND = Path("/Volumes/Data/helixatlas_data/blind_projected_walks_594_v1/controls")
PROTOCOL = "0d80029fac25058298bfd16ecefd66886bbab01e61c9f4903eb2cfaa27d8624e"
NEW = ("cis_crossings", "trans_crossings", "one_start_256")


def crossing_panel(case):
    if case not in NEW:
        return m4.fixture(case)
    base = m4.fixture("no_phase_bridge")
    if case == "trans_crossings":
        a, g = base.templates
        k = 450
        base.templates = (a[:k] + g[k] + a[k + 1 :], g[:k] + a[k] + g[k + 1 :])
        # Marginal raw arms of every core member are identical to those in cis.
        base.sources = [
            replace(s, template=1 - s.template) if s.first > 250 else s for s in base.sources
        ]
    if case == "one_start_256":
        base.sources.append(m4.Source(m4.visible_id("j0"), 1, 139, 377))
        base.copies.append(256)
    else:
        for i, (a, b) in enumerate(((139, 377), (145, 383))):
            for template in (0, 1):
                base.sources.append(m4.Source(m4.visible_id(f"j{i * 2 + template}"), template, a, b))
                base.copies.append(1)
    return base


def raw_call(row, src, site):
    calls = set()
    for seq, quality, start in (
        (row.r1, row.q1, src.first),
        (reverse_complement(row.r2), row.q2[::-1], src.second),
    ):
        offset = site - start
        if 0 <= offset < len(seq) and ord(quality[offset]) - 33 >= 20:
            calls.add(seq[offset])
    if len(calls) > 1:
        raise ValueError("Conflicting mates at a known raw coordinate")
    return next(iter(calls), None)


def phase_truth(panel, sites):
    """Independent minimal two-path mixtures and actual physical molecule owners from both raw arms."""
    observations = set()
    bridges, starts = {}, set()
    alleles = [set(), set()]
    for src, row in m4.rows_for(panel):
        pair = tuple(raw_call(row, src, k) for k in sites)
        observations.add(pair)
        for i, b in enumerate(pair):
            if b is not None:
                alleles[i].add(b)
        if None not in pair:
            if row.pair_id in bridges:
                raise ValueError("Duplicate physical fragment ID")
            bridges[row.pair_id] = "".join(pair)
            starts.add((src.first, src.second))
    haplotypes = ["".join(pair) for pair in product(*(sorted(v) for v in alleles))]
    compatible = lambda p, seq: all(i is None or i == s for i, s in zip(p, seq, strict=True))
    candidates = list(combinations(haplotypes, 2))
    allowed = [
        combo
        for combo in candidates
        if all(any(compatible(obs, seq) for seq in combo) for obs in observations)
    ]
    return {
        "sites": list(sites),
        "two_path_sets_tested": len(candidates),
        "allowed": sorted(map(list, allowed)),
        "bridge_ids": bridges,
        "independent_starts": sorted(starts),
    }


def write_material(case, root, cutadapt, panel=None):
    panel = crossing_panel(case) if panel is None else panel
    folder = root / case
    folder.mkdir()
    paths = [folder / f"raw-{i}.fq.gz" for i in (1, 2)]
    hist = [Counter(), Counter()]
    with ExitStack() as stack:
        handles = [
            stack.enter_context(gzip.GzipFile(filename=str(p), mode="wb", mtime=0, compresslevel=1))
            for p in paths
        ]
        for _, row in m4.rows_for(panel):
            for i, (handle, s, q) in enumerate(
                zip(handles, (row.r1, row.r2), (row.q1, row.q2), strict=True)
            ):
                hist[i][s, q] += 1
                handle.write(f"@{row.pair_id}/{i + 1}\n{s}\n+\n{q}\n".encode())
    manifest = build_index(*paths, folder / "index-v2", cutadapt=cutadapt)
    pdir = folder / "projection"
    pdir.mkdir()
    with WholeIndex(folder / "index-v2") as ix:
        if [(s, r) for s, r in m4.rows_for(panel) if ix.get(r.pair_id) != r]:
            raise ValueError("Raw identity, direction, quality or sequence mismatch")
        image = build_projection(ix, pdir)
    marginals = [fingerprint(sorted((s, q, n) for (s, q), n in arm.items())) for arm in hist]
    metadata = {
        "case": case,
        "seeds": panel.seeds,
        "sources": [vars(src) for src in panel.sources],
        "copies": panel.copies,
        "mates": [digest(p) for p in paths],
        "marginal_multiset_sha256": marginals,
        "input_sha256": digest(folder / "index-v2" / "manifest.json"),
        "pairs": manifest["counts"]["analysis_ready"],
        "groups": manifest["counts"]["sequence_groups"],
        "ports_sha256": image["files"]["ports.u16"],
        "oracle": phase_truth(panel, panel.sites),
    }
    m4.save(folder / "material.json", metadata)
    return metadata


def blind_inventory(folder, projection, panel, sealed):
    """Score projected proposals against source IDs only after loading the sealed prediction."""
    out = {}
    with WholeIndex(folder / "index-v2") as ix:
        for j, name in enumerate(panel.seeds):
            old = BLIND / f"{folder.name}-{j}.gz"
            art = unpack(old)["prediction"]
            if digest(old) != sealed[old.name]["proof"]:
                raise ValueError("Mismatched blind prediction")
            seed = next(s for s in panel.sources if s.name == name)
            sources = {ix.group_for_id(s.name): set() for s in panel.sources}
            for s in panel.sources:
                sources[ix.group_for_id(s.name)].add(s.template)
            reached = {g for g, _ in art["groups"]}
            if art["seed_group"] != ix.group_for_id(name):
                raise ValueError("Wrong historical seed")
            if folder.name == "remote_shared_track":
                truth = {g for g, labs in sources.items() if seed.template in labs}
                membership = {
                    "expected_local_groups": sorted(truth),
                    "foreign_reached": sorted(reached - truth),
                    "local_missed": sorted(truth - reached),
                    "local_reached": sorted(reached & truth),
                }
            else:
                membership = {}
            out[name] = {
                "prior_projection_groups": sorted(reached),
                "prior_forks": [len(v["forks"]) for v in art["views"]],
                "ports_sha256": digest(projection / "ports.u16"),
                "prior_sha256": digest(old),
                **membership,
            }
    return out


def freeze_materials(root, cutadapt):
    if digest(root / "protocol.md") != PROTOCOL:
        raise ValueError("Protocol changed")
    directory = root / "materials"
    directory.mkdir()
    fresh = {case: write_material(case, directory, cutadapt) for case in NEW}
    if (
        fresh["cis_crossings"]["marginal_multiset_sha256"]
        != fresh["trans_crossings"]["marginal_multiset_sha256"]
    ):
        raise ValueError("cis/trans fastq marginal controls differ")
    if fresh["cis_crossings"]["mates"] == fresh["trans_crossings"]["mates"]:
        raise ValueError("Physical linkage should differ")
    bound = {}
    old = json.loads((BLIND / "summary.json").read_bytes())
    for case in m4.CASES:
        folder = DEFAULT_M4 / case
        panel = crossing_panel(case)
        material = m4.require_fastq_receipt(folder)
        projection = M4_PROJECTIONS / case
        bound[case] = {
            "raw_sha256": material["mate_sha256"],
            "index_sha256": digest(folder / "index-v2" / "manifest.json"),
            "m4_qualification_sha256": digest(folder / "acceptance-final.json"),
            "old_projection": blind_inventory(folder, projection, panel, old),
        }
    m4.save(
        directory / "bound.json",
        {
            "protocol_sha256": PROTOCOL,
            "original": bound,
            "new_material_receipts": {
                case: digest(directory / case / "material.json") for case in fresh
            },
        },
    )


def run_mode(index, seeds, gate, *, fallback_cap=None):
    from time import perf_counter

    from scripts.fragment_shared_atlas import SharedAtlas
    from scripts.fragment_whole_inference import InferenceLimits, infer_pair, infer_seed

    atlas = SharedAtlas(index, enabled=True, shape_pruning=gate)
    requested = (
        InferenceLimits()
        if fallback_cap is None
        else InferenceLimits(max_full_alias_fallback=fallback_cap)
    )
    tasks = []
    steps = []
    with atlas.activate():
        for seed in seeds:
            before = atlas.snapshot()
            start = perf_counter()
            t = infer_seed(atlas, seed, m4.GEOMETRY, requested)
            steps.append(
                {
                    "name": seed,
                    "status": t["status"],
                    "wall_seconds": perf_counter() - start,
                    "logical": {
                        k: v
                        for k, v in t.get("work", {}).items()
                        if k not in ("stages", "index_queries")
                    },
                    "atlas": atlas.delta(before),
                }
            )
            tasks.append(t)
        joint = None
        if len(tasks) == 2:
            before = atlas.snapshot()
            start = perf_counter()
            joint = infer_pair(atlas, *tasks, m4.GEOMETRY)
            steps.append(
                {
                    "name": "join",
                    "status": joint["status"],
                    "wall_seconds": perf_counter() - start,
                    "atlas": atlas.delta(before),
                }
            )
    return {"tasks": tasks, "joint": joint, "steps": steps, "atlas": atlas.snapshot()}


def science_hash(run):
    from scripts.fragment_atlas_controls import scientific_task

    return [fingerprint(scientific_task(t)) for t in run["tasks"]] + [fingerprint(run["joint"])]


def actual_paths(phase):
    return sorted(
        sorted("".join(path) for path in option["paths"])
        for option in phase["options"]
        if not option["contradicted_by"]
    )


def audit_case(case, folder, ix, panel, run, prior):
    from scripts.fragment_whole_inference import iter_physical_ids

    groups = m4.members_by_provenance(ix)
    if any(t.get("window") is None for t in run["tasks"]):
        return {
            "success": False,
            "statuses": [t["status"] for t in run["tasks"]],
            "phases": [],
            "windows": {},
        }
    # Enumerate all genomic raw placements for the new small cis/trans/one-start cases as well.
    old_path = folder / "full-pool-oracle.json"
    previous = json.loads(old_path.read_bytes())["windows"] if old_path.exists() else {}
    windows = {}
    active_ids = set().union(*groups.values())
    for t in run["tasks"]:
        name = t["seed"]
        audit = m4.audit_window(t, panel, groups, previous.get(name))
        summary = m4.normalized_window(t["window"])
        additional = {}
        if case in NEW:
            rows = {r.pair_id: r for _, r in m4.rows_for(panel)}
            roles = summary["supported"]
            reached = m4.expand_roles(roles, t, groups, skip_seed=True)
            exact = m4.truth_placements(panel, rows, name)
            additional["literal_all_feasible_poses"] = all(
                set(reached.get(n, ())) == poss for n, poss in exact.items() if n != name
            )
        if case == "remote_shared_track":
            target = prior["old_projection"][name]
            supported = {ix.group_for_id(n) for n in summary["supported"]} | {ix.group_for_id(name)}
            additional["all_projected_misses_restored"] = set(target["local_missed"]) <= supported
            additional["none_of_projected_foreign_certified"] = (
                not set(target["foreign_reached"]) & supported
            )
            additional["exact_source_groups"] = set(target["expected_local_groups"]) == supported
        windows[name] = {
            "status": audit["status"],
            "branch_sites": audit["branch_sites"],
            "minimum_paths": audit["minimum_paths"],
            "placements": audit["placements"],
            "physical_alleles": audit["raw_allele_count_audit"],
            "sparse": audit["sparse"],
            "m4_full_pool": audit["equivalence_to_full_pool"],
            "extra_checks": additional,
            "success": audit["success"] and all(additional.values()),
        }
    joint = run["joint"]
    seed = panel.sources[0]
    expected_frame = next(s.first for s in panel.sources if s.name == panel.seeds[1]) - seed.first
    remote = case == "remote_shared_track"
    expected_phase_n = len(panel.sites) * (len(panel.sites) - 1) // 2
    joint_ok = joint["status"] == ("unresolved" if remote else "joined")
    if remote:
        joint_ok &= not joint["frames"] and not joint["allocations"]
    else:
        joint_ok &= [list(f) for f in joint["frames"]] == [[expected_frame, False]] and bool(
            joint["allocations"]
        )
    phases = []
    for alloc in joint["allocations"]:
        owner_ids = list(iter_physical_ids(ix, alloc["physical_owners"]))
        joint_ok &= (
            set(owner_ids) == active_ids
            and len(owner_ids) == len(active_ids) == alloc["physical_owner_count"]
        )
        joint_ok &= len(alloc["phases"]) == expected_phase_n
        for p in alloc["phases"]:
            raw_sites = tuple(seed.first + i for i in p["sites"])
            truth = phase_truth(panel, raw_sites)
            support = list(iter_physical_ids(ix, p["physical_bridges"]))
            okay = (
                set(support) == set(truth["bridge_ids"])
                and len(support) == len(set(support)) == p["physical_bridge_count"]
                and actual_paths(p) == truth["allowed"]
            )
            phases.append(
                {
                    "local_sites": p["sites"],
                    "raw_sites": raw_sites,
                    "min_path_mixtures": truth["allowed"],
                    "reported_min_path_mixtures": actual_paths(p),
                    "oracle_two_path_combos_examined": truth["two_path_sets_tested"],
                    "compatibility_options_reported": len(p["options"]),
                    "compatible_options": p["remaining"],
                    "physical_bridges": len(support),
                    "independent_bridge_starts": truth["independent_starts"],
                    "raw_owner_set_sha256": fingerprint(sorted(truth["bridge_ids"])),
                    "raw_link_counts": dict(Counter(truth["bridge_ids"].values())),
                    "success": okay,
                }
            )
            joint_ok &= okay
    return {
        "success": joint_ok and all(w["success"] for w in windows.values()),
        "windows": windows,
        "joint_status": joint["status"],
        "frames": joint["frames"],
        "distinct_joint_owners": sorted({a["physical_owner_count"] for a in joint["allocations"]}),
        "phases": phases,
    }


def repeat_control():
    folder = DEFAULT_M4 / "repeated-locus-supplement"
    raw = json.loads((folder / "acceptance-final.json").read_bytes())
    duplicate_ids = raw["duplicate_ids"]
    anchors = {
        m4.visible_id(n): (a - 180, b - 180)
        for n, a, b in (
            ("seed", 180, 260),
            ("l_1", 120, 185),
            ("l_2", 150, 220),
            ("r_1", 255, 325),
            ("r_2", 305, 365),
        )
    }
    exact = set(product(((-115, -100), (185, 200)), repeat=4))
    out = {}
    with WholeIndex(folder / "index-v2") as ix:
        for mode in (False, True):
            run = run_mode(ix, (m4.visible_id("l_1"), "seed"), mode)
            t = run["tasks"][1]
            actual = set()
            for explanation in t["window"]["explanations"]:
                placed = dict(explanation["placements"])
                if all(placed[n] == p for n, p in anchors.items()):
                    actual.add(tuple(placed[n] for n in duplicate_ids))
            scarce = run_mode(ix, ("seed",), mode, fallback_cap=2)["tasks"][0]
            passed = (
                actual == exact
                and t["representation"] == "full_physical_rows"
                and scarce["status"] == "resource_unresolved"
                and not scarce["window"]
            )
            out["on" if mode else "off"] = {
                "science": science_hash(run),
                "assignments": len(actual),
                "status": t["status"],
                "physical_counts": t["physical_counts"],
                "restricted_status": scarce["status"],
                "restricted_reason": scarce["reason"],
                "success": passed,
            }
    return {
        "modes": out,
        "success": all(s["success"] for s in out.values())
        and out["off"]["science"] == out["on"]["science"],
    }


def implementation():
    from scripts.fragment_atlas_controls import sources

    base = sources()
    base.update(
        {
            p.name: digest(p)
            for p in (
                Path(__file__),
                Path(__file__).with_name("fragment_stage4_join.py"),
                Path(__file__).with_name("fragment_coordinate_filter.py"),
                Path(__file__).with_name("fragment_route_shape.py"),
            )
            if p.exists()
        }
    )
    return base


def qualify(root, run_id, cases):
    from scripts.fragment_whole_runstate import pack

    if digest(root / "protocol.md") != PROTOCOL:
        raise ValueError("Changed preregistration")
    dest = root / run_id
    dest.mkdir()
    bound = json.loads((root / "materials" / "bound.json").read_bytes())
    frozen = implementation()
    summaries = {}
    for case in cases:
        local = dest / case
        local.mkdir()
        folder = root / "materials" / case if case in NEW else DEFAULT_M4 / case
        expected = bound["original"].get(case, {})
        index_digest = digest(folder / "index-v2" / "manifest.json")
        if case in NEW:
            if digest(folder / "material.json") != bound["new_material_receipts"][case]:
                raise ValueError("New material changed")
            if index_digest != json.loads((folder / "material.json").read_bytes())["input_sha256"]:
                raise ValueError("New index changed")
        elif index_digest != expected["index_sha256"]:
            raise ValueError("Original index changed")
        panel = crossing_panel(case)
        with WholeIndex(folder / "index-v2") as ix:
            modes = {}
            for flag in (False, True):
                mode = "on" if flag else "off"
                out = run_mode(ix, panel.seeds, flag)
                target = local / (mode + ".json.gz")
                pack(target, out)
                modes[mode] = {
                    "sealed_sha256": digest(target),
                    "science_sha256": science_hash(out),
                    "steps": out["steps"],
                }
            # Both scientific outputs are sealed before the known raw templates are used for scoring.
            for mode, record in modes.items():
                record["audit"] = audit_case(
                    case, folder, ix, panel, unpack(local / (mode + ".json.gz")), expected
                )
            same = modes["off"]["science_sha256"] == modes["on"]["science_sha256"]
            old_match = None
            if case in m4.CASES:
                old = Path(
                    "/Volumes/Data/helixatlas_data/shared_atlas_594_v1/controls/quality-catalog-final"
                ) / (case + ".json")
                previous = json.loads(old.read_bytes())["runs"]["on"][0]["science_sha256"]
                old_match = previous == modes["off"]["science_sha256"]
            physical_ok = all(m["audit"]["success"] for m in modes.values())
            charged = all(
                a.get("logical", {}).get("structural_function_calls")
                == b.get("logical", {}).get("structural_function_calls")
                for a, b in zip(modes["off"]["steps"], modes["on"]["steps"], strict=True)
            )
            counts = Counter()
            for step in modes["on"]["steps"]:
                counts.update(step["atlas"]["counters"])
            stats = {k: v for k, v in counts.items() if k.startswith("shape.") or "filter." in k}
            summaries[case] = {
                "science_sha_equal_on_off": same,
                "off_matches_prior_frozen_science": old_match,
                "structural_charge_equal": charged,
                "physical_truth_matches": physical_ok,
                "filter_counts": stats,
                "phases": modes["on"]["audit"]["phases"],
                "statuses": [x["status"] for x in modes["on"]["steps"]],
                "success": same and charged and physical_ok and old_match is not False,
            }
            m4.save(
                local / "receipt.json",
                {
                    "summary": summaries[case],
                    "modes": modes,
                    "index_sha256": index_digest,
                    "old_projection": expected.get("old_projection"),
                    "implementation": frozen,
                },
            )
        if frozen != implementation():
            raise RuntimeError("Source changed during scientific run")
        print(case, summaries[case]["success"], stats, flush=True)
    repeated = repeat_control() if not set(cases) < set(m4.CASES + NEW) else None
    if frozen != implementation():
        raise RuntimeError("Source changed during scientific run")
    all_counts = Counter()
    for case in summaries.values():
        all_counts.update(case["filter_counts"])
    result = {
        "gate_work_total_separate_units": dict(all_counts),
        "offset_hypotheses_reduced_before_literal_checks": all_counts["offset_filter.pruned_offsets"]
        > 0,
        "requires_supplement_for_planted_junction_gate": "corridor-supplement",
        "preregistration_sha256": PROTOCOL,
        "inputs_sha256": digest(root / "materials" / "bound.json"),
        "implementation": frozen,
        "cases": summaries,
        "repeated_placements": repeated,
        "all_science_matches": all(s["success"] for s in summaries.values())
        and (repeated is None or repeated["success"]),
    }
    m4.save(dest / "summary.json", result)
    if (
        not result["all_science_matches"]
        or not result["offset_hypotheses_reduced_before_literal_checks"]
    ):
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("materials", "qualify"))
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--cutadapt")
    parser.add_argument("--run-id", default="qualification-v1")
    parser.add_argument("--case", choices=m4.CASES + NEW, action="append")
    args = parser.parse_args()
    if args.action == "materials":
        if not args.cutadapt:
            parser.error("--cutadapt required for materials")
        freeze_materials(args.output, args.cutadapt)
    else:
        qualify(args.output, args.run_id, args.case or m4.CASES + NEW)


if __name__ == "__main__":
    main()
