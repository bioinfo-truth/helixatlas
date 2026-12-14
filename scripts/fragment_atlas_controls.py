"""Cross-window reuse controls against the frozen M4 whole-library inputs."""

from __future__ import annotations

import argparse
import json
import os
import resource
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

from scripts import fragment_whole_scaling as m4
from scripts.fragment_shared_atlas import SharedAtlas
from scripts.fragment_whole_index import WholeIndex, validate_index
from scripts.fragment_whole_inference import infer_pair, infer_seed, iter_physical_ids

PROTOCOL = "b176469ef29ea86b7d5227599d229cd25c29d9f528fa5fec459c8817bd5838eb"
ORDERS = ((False, True), (True, False), (True, False), (False, True))
DEFAULT_M4 = Path("/Volumes/Data/helixatlas_data/production_m4_594_v1/controls")
DEFAULT_OUTPUT = Path("/Volumes/Data/helixatlas_data/shared_atlas_594_v1/controls")
KINDS = (
    "source_projection",
    "trunk_projection",
    "directed_tangent",
    "raw_overlap",
    "paired_overlap",
    "paired_geometry",
    "index_lookup_groups",
    "quality_catalog",
)


def fingerprint(obj):
    from hashlib import sha256

    return sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


def sources():
    files = m4.source_fingerprints()
    root = Path(__file__).resolve().parent
    for name in (
        "fragment_shared_atlas.py",
        "fragment_seed_geometry.py",
        "fragment_strand_directions.py",
        "fragment_atlas_controls.py",
        "dynamic_local_deconvolution.py",
    ):
        files[name] = m4.digest(root / name)
    return files


def scientific_task(task):
    """Exclude measured cost. Preserve all candidates, rejected proofs, alternatives and physical handles."""
    return {k: v for k, v in task.items() if k not in ("timings", "work")}


def logical_work(task):
    work = task.get("work", {})
    return {
        key: work.get(key)
        for key in (
            "global_queries",
            "sequence_groups",
            "quality_classes",
            "physical_members",
            "physical_rows_read",
            "inference_role_rows",
            "structural_function_calls",
            "path_transitions",
            "paired_proof_operations",
        )
    }


def peak_rss_bytes():
    n = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return n if sys.platform == "darwin" else n * 1024


def run_arm(index, seeds, enabled):
    atlas = SharedAtlas(index, enabled=enabled)
    windows, measured = [], []
    results = []
    joint = None
    with atlas.activate():
        for seed in seeds:
            before = atlas.snapshot()
            start = perf_counter()
            task = infer_seed(atlas, seed, m4.GEOMETRY)
            elapsed = perf_counter() - start
            windows.append(task)
            measured.append(
                {
                    "name": seed,
                    "seconds": elapsed,
                    "timings": task.get("timings"),
                    "status": task["status"],
                    "logical": logical_work(task),
                    "atlas": atlas.delta(before),
                }
            )
            results.append(fingerprint(scientific_task(task)))
        if len(seeds) == 2:
            before = atlas.snapshot()
            start = perf_counter()
            joint = infer_pair(atlas, *windows, m4.GEOMETRY)
            elapsed = perf_counter() - start
            measured.append(
                {
                    "name": "reciprocal_join",
                    "seconds": elapsed,
                    "status": joint["status"],
                    "atlas": atlas.delta(before),
                }
            )
            results.append(fingerprint(joint))
    info = {
        "mode": "on" if enabled else "off",
        "seconds": sum(x["seconds"] for x in measured),
        "steps": measured,
        "science_sha256": results,
        "atlas": atlas.snapshot(),
        "process_peak_rss_bytes": peak_rss_bytes(),
    }
    return info, windows, joint


def audit(index, panel, tasks, joint, folder, groups, qualified):
    oracle = folder / "full-pool-oracle.json"
    old = json.loads(oracle.read_bytes()) if oracle.exists() else {}
    all_ids = set().union(*groups.values())
    windows = {}
    for task in tasks:
        seed = task["seed"]
        test = m4.audit_window(task, panel, groups, old.get("windows", {}).get(seed))
        baseline = qualified["windows"][seed]
        stable = all(
            test.get(k) == baseline.get(k)
            for k in ("status", "minimum_paths", "branch_sites", "placements", "public_placement_totals")
        )
        windows[seed] = {
            k: test.get(k)
            for k in (
                "status",
                "minimum_paths",
                "branch_sites",
                "placements",
                "raw_allele_count_audit",
                "equivalence_to_full_pool",
            )
        }
        windows[seed].update(m4_public_fields_match=stable, success=test["success"] and stable)
    joint_matches = (
        joint["status"] == qualified["joint"]["status"]
        and [list(x) for x in joint["frames"]] == qualified["joint"]["frames"]
    )
    phases = []
    physical_owners = []
    anchor = next(s for s in panel.sources if s.name == panel.seeds[0])
    for a, previous in zip(joint["allocations"], qualified["joint"]["allocations"], strict=True):
        recovered = list(iter_physical_ids(index, a["physical_owners"]))
        physical_owners.append(len(recovered))
        joint_matches &= (
            set(recovered) == all_ids
            and len(recovered) == len(all_ids) == a["physical_owner_count"]
            and len(a["phases"]) == len(previous["phases"])
        )
        for phase in a["phases"]:
            same, expected = m4.audit_phase(panel, anchor, phase)
            observed = list(iter_physical_ids(index, phase["physical_bridges"]))
            exact = (
                len(observed) == len(expected) == phase["physical_bridge_count"]
                and set(observed) == expected
            )
            phases.append(
                {
                    "sites": phase["sites"],
                    "raw_bridge_ids_match": exact,
                    "bridges": len(expected),
                    "all_feasible_paths_match": same,
                    "paths_remaining": phase["remaining"],
                }
            )
            joint_matches &= same and exact
    return {
        "windows": windows,
        "joint_status": joint["status"],
        "physical_owners": physical_owners,
        "frames": joint["frames"],
        "phases": phases,
        "success": all(w["success"] for w in windows.values()) and joint_matches,
    }


def prepare_case(index, folder, panel):
    hashes = m4.require_fastq_receipt(folder)["mate_sha256"]
    previous = json.loads((folder / "acceptance-final.json").read_bytes())
    manifest = index.root / "manifest.json"
    if (
        hashes != previous["paired_fastq_sha256"]
        or m4.digest(manifest) != previous["index_manifest_sha256"]
    ):
        raise ValueError("Inputs differ from archived M4 qualification")
    rows_checked = 0
    for (_, expected), actual in zip(m4.rows_for(panel), index.iter_rows(), strict=True):
        if actual != expected:
            raise ValueError(f"Physical row changed: {actual.pair_id}")
        rows_checked += 1
    return {
        "raw_sha256": hashes,
        "index_manifest_sha256": m4.digest(manifest),
        "m4_receipt_sha256": m4.digest(folder / "acceptance-final.json"),
        "actual_raw_ids_pairs_qualities": rows_checked,
    }, previous


def counter(step, kind, field):
    return step["atlas"]["counters"].get(kind + "." + field, 0)


def second_seed_costs(off, warm, cold):
    """Fresh shared-window control isolates preceding-window reuse from within-window hits."""
    second = {}
    for k in KINDS:
        off_work = counter(off, k, "executions")
        on_work = counter(warm, k, "executions")
        cold_work = counter(cold, k, "executions")
        across = counter(warm, k, "cross_window_hits")
        second[k] = {
            "off_executions": off_work,
            "on_executions": on_work,
            "fresh_on_executions": cold_work,
            "cross_window_hits": across,
            "cross_seed_group_hits": counter(warm, k, "cross_seed_group_hits"),
            "warm_saves_vs_fresh_on": cold_work - on_work,
            "warm_saves_vs_off": off_work - on_work,
        }
    return second


def medians(rows):
    return {
        "median_total_seconds": median(r["seconds"] for r in rows),
        "median_step_seconds": [
            median(x["steps"][i]["seconds"] for x in rows) for i in range(len(rows[0]["steps"]))
        ],
        "peak_charged_bytes": max(x["atlas"]["counters"].get("peak_charged_bytes", 0) for x in rows),
        "max_process_peak_rss_bytes": max(x["process_peak_rss_bytes"] for x in rows),
    }


def compare_case(index, panel, folder):
    material, qualified = prepare_case(index, folder, panel)
    groups = m4.members_by_provenance(index)
    arm_rows = {mode: [] for mode in ("off", "on")}
    audits = {}
    for rep, order in enumerate(ORDERS):
        for enabled in order:
            arm, tasks, joint = run_arm(index, panel.seeds, enabled)
            arm_rows[arm["mode"]].append(arm)
            if rep == 0:
                audits[arm["mode"]] = audit(index, panel, tasks, joint, folder, groups, qualified)
    cold, _, _ = run_arm(index, (panel.seeds[1],), True)
    off, on = arm_rows["off"][0], arm_rows["on"][0]
    expected = off["science_sha256"]
    checks = {
        "different_seed_sequences": (index.get(panel.seeds[0]).r1, index.get(panel.seeds[0]).r2)
        != (index.get(panel.seeds[1]).r1, index.get(panel.seeds[1]).r2),
        "scientific_outputs_match_across_modes_and_replicates": all(
            r["science_sha256"] == expected for rows in arm_rows.values() for r in rows
        ),
        "independent_cold_second_seed_science_matches": cold["science_sha256"][0] == expected[1],
        "independent_truth_and_physical_evidence": all(a["success"] for a in audits.values()),
    }
    second = second_seed_costs(off["steps"][1], on["steps"][1], cold["steps"][0])
    checks["logical_budgets_equal"] = all(
        [t["logical"] for t in item["steps"][:2]] == [t["logical"] for t in off["steps"][:2]]
        for rows in arm_rows.values()
        for item in rows
    )
    baseline_totals = {
        k: v
        for k, v in off["steps"][0]["logical"].items()
        if k in ("path_transitions", "paired_proof_operations")
    }
    summary = {
        "seeds": panel.seeds,
        "material": material,
        "checks": checks,
        "second_seed": second,
        "logical_primary": baseline_totals,
        "physical_rows_read_per_seed": {
            mode: [t["atlas"]["counters"].get("physical_rows_read", 0) for t in rows[0]["steps"][:2]]
            for mode, rows in arm_rows.items()
        },
        "phase_site_pairs": len(audits["on"]["phases"]),
        "primary_branch_sites": audits["on"]["windows"][panel.seeds[0]]["branch_sites"],
        "modes": {k: medians(rows) for k, rows in arm_rows.items()},
        "median_paired_total_seconds_saved": median(
            a["seconds"] - b["seconds"] for a, b in zip(arm_rows["off"], arm_rows["on"], strict=True)
        ),
    }
    return {
        "case": folder.name,
        "success": all(checks.values()),
        "summary": summary,
        "audits": audits,
        "arm_order": ORDERS,
        "runs": arm_rows,
        "independent_cold_second_seed": cold,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("--input", type=Path, default=DEFAULT_M4)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--case", choices=m4.CASES, action="append")
    parser.add_argument(
        "--compare-with",
        type=Path,
        help="Sealed prior run directory, for case-by-case science and timing comparison",
    )
    args = parser.parse_args()
    if os.environ.get("PYTHONHASHSEED") != "0":
        parser.error("Run frozen controls with PYTHONHASHSEED=0")
    if m4.digest(args.output / "preregistration.md") != PROTOCOL:
        raise ValueError("Protocol digest mismatch")
    directory = args.output / args.run_id
    directory.mkdir()
    frozen = sources()
    results = []
    for case in args.case or m4.CASES:
        folder = args.input / case
        validate_index(folder / "index-v2", r1=folder / "raw-1.fq.gz", r2=folder / "raw-2.fq.gz")
        with WholeIndex(folder / "index-v2") as index:
            result = compare_case(index, m4.fixture(case), folder)
        if args.compare_with:
            prior_file = args.compare_with / (case + ".json")
            previous = json.loads(prior_file.read_bytes())
            comparison = {
                "prior_receipt_sha256": m4.digest(prior_file),
                "identical_science": all(
                    previous["runs"][mode][0]["science_sha256"]
                    == result["runs"][mode][0]["science_sha256"]
                    for mode in ("off", "on")
                ),
                "same_raw_input": previous["summary"]["material"] == result["summary"]["material"],
                "prior_mode_stats": previous["summary"]["modes"],
                "prior_physical_rows_per_seed": previous["summary"]["physical_rows_read_per_seed"],
            }
            result["summary"]["prior_comparison"] = comparison
            result["success"] &= comparison["identical_science"] and comparison["same_raw_input"]
        result.update(sources=frozen, protocol_sha256=PROTOCOL)
        m4.save(directory / (case + ".json"), result)
        if sources() != frozen:
            raise RuntimeError("Scientific source changed within experiment")
        results.append(result)
        print(case, result["success"], result["summary"]["second_seed"]["raw_overlap"], flush=True)
    cross = any(
        r["summary"]["second_seed"][kind]["warm_saves_vs_fresh_on"] > 0
        and r["summary"]["second_seed"][kind]["cross_window_hits"] > 0
        for r in results
        for kind in ("raw_overlap", "paired_overlap")
    )
    depth = [r["summary"] for r in results if r["case"].startswith("sparse_depth_")]
    structure = [r["summary"] for r in results if r["case"].startswith("structure_")]
    invariants = {"all_10_cases": {r["case"] for r in results} == set(m4.CASES)}
    if len(depth) == 3:
        invariants["fixed_depth_atomic_work"] = all(
            r["logical_primary"] == depth[0]["logical_primary"]
            and r["second_seed"] == depth[0]["second_seed"]
            for r in depth
        )
    if len(structure) == 4:
        ordered = sorted(structure, key=lambda r: len(r["primary_branch_sites"]))
        invariants["fixed_physical_depth_and_structure"] = (
            all(r["material"]["actual_raw_ids_pairs_qualities"] == 2000 for r in ordered)
            and [len(r["primary_branch_sites"]) for r in ordered] == [0, 1, 2, 4]
            and [r["phase_site_pairs"] for r in ordered] == [0, 0, 1, 6]
        )
    ok = all(r["success"] for r in results) and cross and (bool(args.case) or all(invariants.values()))
    summary = {
        "success": ok,
        "cross_window_raw_evidence_reused": cross,
        "scaling_checks": invariants,
        "case_count": len(results),
        "sources": frozen,
        "protocol_sha256": PROTOCOL,
        "cases": {r["case"]: r["summary"] for r in results},
        "scope": "Two distinct predetermined seeds per library; no whole-window answers cached. Four paired OFF/ON observations, and an independent cache for seed two.",
    }
    m4.save(directory / "summary.json", summary)
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
