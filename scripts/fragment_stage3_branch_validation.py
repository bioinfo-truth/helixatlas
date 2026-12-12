"""Validate exact fixed-footprint covers and replay frozen stage 3 windows."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import asdict, replace
from itertools import combinations, product
import json
from pathlib import Path
from random import Random
import signal
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from zlib import crc32

from scripts.fragment_adapter_qc import mate_paths
from scripts.fragment_adapter_qc_validation import WindowTimedOut, alarm_expired, record_alignment_input
from scripts.fragment_conflict_cover import ConflictFit, solve_fixed_cover, solve_stage3_boundary
from scripts.dynamic_local_deconvolution import Molecule, Placement, Shape
from scripts.factorized_local_deconvolution import Constraint
from scripts.fragment_engine_validation import exact_minima
from scripts.fragment_frontier_context import audit_context
from scripts.fragment_frontier_postings import PackedTargetPostings
from scripts.fragment_growth_engine import Anchor, Growth, GrowthConfig, Layout, Proof
from scripts.fragment_indexed_context_validation import decoy_control, phase_controls, repeat_control, sparse_control
from scripts.fragment_occurrence import solve_supported
from scripts.fragment_occurrence_capacity import fit_capacity
from scripts.fragment_pair_frontier import PairedFrontier
from scripts.fragment_placed_quality import audit_placed_quality
from scripts.fragment_raster import BASE
from scripts.fragment_real_fastq import admissible_seed_quality, fastq_pairs, seed_offset
from scripts.fragment_stage3_acceptance import (
    VIEWS, calibrated, encode_layouts, options, pool_and_geometry, read_json, score_options, seed_screen, sha, write_json,
)


OLD = {"inStrain_holdout": "SRR12324252", "inStrain_branch_raw": "SRR12324253",
       "inStrain_branch_clean": "SRR12324253", "Treichel_clean": "ERR14788580"}
NEW = {"fresh_52_replicate": "SRR12324251", "fresh_53_replicate": "SRR12324253"}
BOUNDARY_BUDGET, SCENARIO_BUDGET = 200_000, 40_000
WINDOW_SECONDS = 90


def synthetic():
    rng = Random(58139)
    shape = Shape(tuple((site, ("A", "G")) for site in range(3)), ())
    candidates = tuple("".join(bases) for bases in product("AG", repeat=3))
    tested = 0
    for count in range(1, 10):
        for _ in range(8):
            rows = tuple(Constraint((tuple((site, rng.choice("AG")) for site in range(3) if rng.random() < 0.65),), ())
                         for _ in range(count))
            fit, status = solve_fixed_cover(shape, rows)
            assert status == "bounded_complete" and fit.accepts_minimum(fit.witness_paths)
            answers = exact_minima(shape.sites, rows)
            expected = {tuple(sorted(value)) for value in answers}
            assert {paths for paths in combinations(candidates, fit.minimum_paths) if fit.accepts_minimum(paths)} == expected
            assert not fit.accepts_minimum((*fit.witness_paths[:-1], "NNN"))
            tested += 1
    forced = tuple(Constraint((tuple(enumerate(path)),), ()) for path in candidates[:6])
    beyond, _ = solve_stage3_boundary(shape, forced)
    assert isinstance(beyond, ConflictFit) and beyond.minimum_paths == beyond.clique_lower_bound == 6
    assert beyond.accepts_minimum(candidates[:6]) and not beyond.accepts_minimum(candidates[1:7])
    assert solve_fixed_cover(shape, forced, budget=1)[1] == "resource_unresolved"
    pairs = Constraint((((0, "A"),), ((0, "G"),)), ())
    delegated, _ = solve_stage3_boundary(shape, (pairs,))
    assert not isinstance(delegated, ConflictFit) and delegated.minimum_paths == 1
    molecules = {path: Molecule((Placement((0, 5), 155, tuple(enumerate(path))),), ()) for path in candidates[:6]}
    anchors = (Anchor(None, 0, 0, (0, 150)), Anchor(None, 1, 5, (5, 155)))
    layouts = tuple(Layout(name, (0, 5)) for name in molecules)
    proofs = {layout: (Proof(0, (layout,), anchors, ()),) for layout in layouts}
    molecules["pending"] = Molecule((), ())
    growth = Growth("bounded_complete", molecules, proofs, {}, (), 0)
    legacy = solve_supported(growth, (), SCENARIO_BUDGET, BOUNDARY_BUDGET, path_state="constraints")
    routed = solve_supported(growth, (), SCENARIO_BUDGET, BOUNDARY_BUDGET, path_state="constraints",
                             boundary_solver=solve_stage3_boundary)
    assert legacy.status == "resource_unresolved" and routed.minimum_paths == 6
    assert routed.explanations[0].scenario.unresolved == {"pending"}
    assert routed.accepts_minimum(candidates[:6])
    from scripts.fragment_context_end_to_end_synthetic import SEEDS
    return {"exact_cover_oracles": tested, "forced_six": asdict(beyond), "decoy": decoy_control(),
            "forced_six_after_exact_allocation": routed.minimum_paths,
            "repeat": repeat_control(), "phase": {number: phase_controls(number) for number in SEEDS},
            "sparse": {number: sparse_control(number) for number in SEEDS}}


def old_directory(stage):
    return stage / "validation/stage3_final_acceptance"


def load_ready(paths):
    return [row for row in fastq_pairs(*paths) if crc32(row.pair_id.encode()) % 8 != 0
            and len(row.r1) == len(row.r2) == 150 and not set(row.r1 + row.r2) - BASE.keys()]


def freeze_clean(stage, output, case):
    name = NEW[case]
    original_file = output / f"{name}.freeze.json"
    original = read_json(original_file)
    raw_paths = tuple(Path(path) for path in original["files"])
    _, config = pool_and_geometry(raw_paths, calibrated(stage, name))
    positions = {row.pair_id: i + original["skip_pairs"] for i, row in enumerate(fastq_pairs(*raw_paths), 1)
                 if i > 240_000}
    cleaned = output / f"{name}_fresh_qc"
    clean_paths = mate_paths(cleaned / "pe150")
    rows = load_ready(clean_paths)
    samples = []
    for seed in rows:
        if seed.pair_id not in positions or not admissible_seed_quality(seed, config.overlap, True):
            continue
        offset = seed_offset(seed, config.overlap)
        if offset is not None and config.minimum_insert <= offset + 150 <= config.maximum_insert:
            samples.append((seed, offset))
            if len(samples) == 96:
                break
    if len(samples) != 96:
        raise ValueError(f"only {len(samples)} eligible seeds in {case}")
    root, offset = samples[0]
    graph = PairedFrontier(root, offset, rows, config)
    index = PackedTargetPostings(graph, VIEWS)
    screen = []
    for seed, offset in samples:
        repeat, one_end, two_ends = seed_screen(graph, index, seed, offset)
        screen.append({"seed": seed.pair_id, "ordinal": positions[seed.pair_id], "repeat": repeat,
                       "one_end": one_end, "two_ends": two_ends})
    used, chosen = set(), []
    for field, stratum, factor in (("repeat", "repeat", -1), ("one_end", "one_end", -1), ("two_ends", "sparse", 1)):
        choices = sorted((item for item in screen if item["seed"] not in used),
                         key=lambda item: (factor * item[field], item["ordinal"]))[:4]
        for choice in choices:
            used.add(choice["seed"])
            chosen.append(choice | {"stratum": stratum})
    assert len(used) == 12
    write_json(output / f"{case}.clean_freeze.json", {"run": name, "raw_slice_sha256": sha(original_file),
               "qc_sha256": sha(cleaned / "adapter_qc.json"), "files": list(map(str, clean_paths)),
               "file_sha256": {str(path): sha(path) for path in clean_paths}, "geometry": asdict(config),
               "raw_screening": screen, "seeds": chosen})


def choose_material(stage, output, case):
    if case in NEW:
        frozen = read_json(output / f"{case}.clean_freeze.json")
        paths = tuple(Path(path) for path in frozen["files"])
        if any(frozen["file_sha256"][str(path)] != sha(path) for path in paths):
            raise ValueError(f"input changed after the independent freeze: {case}")
        return frozen, paths
    name = OLD[case]
    folder = old_directory(stage)
    frozen = read_json(folder / f"{name}.freeze.json")
    frozen["geometry"] = read_json(folder / f"{name}.discovery.json")["geometry"]
    if case == "Treichel_clean":
        paths = mate_paths(stage / "validation/fragment_adapter_qc_treichel/cleaned/pe150")
    elif case != "inStrain_branch_raw":
        paths = mate_paths(output / f"{name}_old_qc/pe150")
    else:
        paths = tuple(Path(path) for path in frozen["files"])
    return frozen, paths


def solve_context(audit, *, exact_fallback_covers=False):
    fit = audit.fit
    growth = fit.inference.growth
    if growth.status != "bounded_complete":
        return fit
    if fit.capacity_mode == "compressed":
        inference, capacity = fit_capacity(growth, fit.owners, BOUNDARY_BUDGET, path_state="constraints",
                                           boundary_solver=solve_stage3_boundary)
        return replace(fit, inference=inference, capacity=capacity, resource_stage=(
            "local_path_solver" if inference.status == "resource_unresolved" else None))
    kwargs = {"boundary_solver": solve_stage3_boundary} if exact_fallback_covers else {}
    inference = solve_supported(growth, fit.ambiguous, SCENARIO_BUDGET, BOUNDARY_BUDGET, path_state="constraints", **kwargs)
    return replace(fit, inference=inference, resource_stage=(
        "local_paths_or_allocations" if inference.status == "resource_unresolved" else None))


def discover_window(root, rows, config, offset, *, exact_fallback_covers=False):
    begin = perf_counter()
    graph = PairedFrontier(root, offset, rows, config)
    postings = PackedTargetPostings(graph, VIEWS)
    indexed = perf_counter()
    frontier = graph.extend(VIEWS, target_postings=postings)
    found = perf_counter()
    audit = audit_context(frontier, recognition_only=True)
    verified = perf_counter()
    fit = solve_context(audit, exact_fallback_covers=exact_fallback_covers)
    solved = perf_counter()
    inference = fit.inference
    proof = [asdict(detail.fit) for detail in inference.explanations if isinstance(detail.fit, ConflictFit)]
    kwargs = {"boundary_solver": solve_stage3_boundary} if exact_fallback_covers else {}
    quality = audit_placed_quality(fit, **kwargs)
    return {"status": inference.status, "minimum_paths": inference.minimum_paths,
            "resource_stage": fit.resource_stage, "symbolic_covers": proof,
            "branch_sites_independent_starts": [entry["site"] for entry in quality["allele_support"] if len(entry["confirmed"]) >= 2],
            "conditional_quality_status": quality["status"], "conditional_quality_paths": quality["minimum_local_paths"],
            "work": sum(detail.fit.transitions_checked for detail in inference.explanations),
            "build_seconds": indexed-begin, "search_seconds": found-indexed, "verify_seconds": verified-found,
            "solve_seconds": solved-verified, "candidates": encode_layouts(frontier.placements, graph),
            "supported": encode_layouts(audit.supported, graph)}


def discover(stage, output, case, *, exact_fallback_covers=False):
    frozen, paths = choose_material(stage, output, case)
    geometry = frozen["geometry"] | {"allowed_inserts": tuple(frozen["geometry"]["allowed_inserts"])}
    config = GrowthConfig(**geometry)
    begin = perf_counter()
    if case == "inStrain_branch_raw":
        rows = [row for _, row in pool_and_geometry(paths, calibrated(stage, frozen["run"]))[0]]
    else:
        rows = load_ready(paths)
    elapsed_read = perf_counter() - begin
    wanted = {item["seed"]: item for item in frozen["seeds"]}
    roots = {row.pair_id: row for row in rows if row.pair_id in wanted}
    windows = []
    earlier_handler = signal.signal(signal.SIGALRM, alarm_expired)
    try:
        for name, item in sorted(wanted.items()):
            record = {"seed": name, "stratum": item["stratum"], "candidates": [], "supported": [],
                      "status": "seed_outside_clean_pe150"}
            root = roots.get(name)
            offset = None if root is None else seed_offset(root, config.overlap)
            if offset is not None:
                record["seed_insert"] = offset + 150
                signal.setitimer(signal.ITIMER_REAL, WINDOW_SECONDS)
                try:
                    record.update(discover_window(root, rows, config, offset, exact_fallback_covers=exact_fallback_covers))
                except WindowTimedOut:
                    record.update(status="operational_unfinished", elapsed_limit_seconds=WINDOW_SECONDS)
                finally:
                    signal.setitimer(signal.ITIMER_REAL, 0)
            windows.append(record)
            print(case, name, record["status"], record.get("minimum_paths"), flush=True)
    finally:
        signal.signal(signal.SIGALRM, earlier_handler)
    write_json(output / f"{case}.discovery.json", {"case": case, "run": frozen["run"], "files": list(map(str, paths)),
               "exact_fallback_covers": exact_fallback_covers,
               "raw_read_seconds": elapsed_read, "geometry": asdict(config), "windows": windows})


def score(stage, output, case):
    sys.path.insert(0, str(stage / "metadata"))
    from mock_reference_calibration import mapped_pairs, panel_selection, read_panel

    source = output / f"{case}.discovery.json"
    result = read_json(source)
    name = result["run"]
    old = {} if case in NEW else {row["seed"]: row for row in read_json(old_directory(stage)/f"{name}.score.json")["windows"]}
    targets = {row["seed"] for row in result["windows"] if "seed_insert" in row}
    targets.update(tag for row in result["windows"] for key in ("candidates", "supported") for group in row[key] for tag in group["ids"])
    with TemporaryDirectory(dir=output, prefix=f".{case}_ref_") as temp:
        folder = Path(temp)
        panel = folder / "panel.fasta"
        amounts, input_files = panel_selection(name)
        read_panel(panel, amounts, **input_files)
        mates = record_alignment_input(tuple(Path(path) for path in result["files"]), folder, targets)
        positions = {tag: (first, second, length) for tag, first, second, length in mapped_pairs(panel, mates, 4)}
    good = {"correct", "truth_retained_in_alternatives"}
    wrong = {"different_coordinate", "different_direction"}
    scores = []
    for window in result["windows"]:
        candidate, supported = (score_options(options(window[key]), positions, window)[0] if "seed_insert" in window else {}
                                for key in ("candidates", "supported"))
        before = old.get(window["seed"], {}).get("scored_placements", {}).get("baseline", {})
        known = {tag for tag, record in before.items() if record["status"] in good}
        retained = {tag for tag in known if supported.get(tag, {}).get("status") in good
                    and json.loads(json.dumps(supported[tag]["truth"])) == before[tag]["truth"]}
        valid = {status for status in (item["status"] for item in candidate.values()) if status in wrong | {"truth_retained_in_alternatives"}}
        scores.append({"seed": window["seed"], "status": window["status"], "stratum": window["stratum"],
                       "old_known": len(known), "old_retained": len(retained), "missing_known": sorted(known - retained),
                       "confirmed_mistakes": sorted(tag for tag, row in supported.items()
                                                    if row["status"] in wrong and len(row["alternatives"]) == 1),
                       "score": {key: dict(Counter(item["status"] for item in records.values()))
                                 for key, records in (("candidates", candidate), ("supported", supported))},
                       "branch_sites": window.get("branch_sites_independent_starts", []), "minimum_paths": window.get("minimum_paths"),
                       "repeat_or_misattachment_challenge": bool(valid) and window["stratum"] in ("repeat", "one_end"),
                       "scored_placements": {"candidates": candidate, "supported": supported}})
    write_json(output / f"{case}.score.json", {"run": name, "source_sha256": sha(source), "windows": scores})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("synthetic", "freeze_clean", "discover", "score"))
    parser.add_argument("--stage", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--case", choices=(*OLD, *NEW))
    parser.add_argument("--exact-fallback-covers", action="store_true", help="also solve fixed covers inside valid placement scenarios")
    parser.add_argument("--legacy-frontier", action="store_true", help="replay the earlier frontier-only discovery")
    parser.add_argument("--material", type=Path, help="directory containing the frozen material, if separate from output")
    args = parser.parse_args()
    if args.action == "synthetic":
        print(json.dumps(synthetic(), indent=2))
    elif args.action == "discover":
        if args.legacy_frontier or args.exact_fallback_covers:
            discover(args.stage, args.output, args.case, exact_fallback_covers=args.exact_fallback_covers)
        else:
            from scripts.fragment_stage3_integrated_validation import discover_case
            discover_case(args.stage, args.output, args.case, args.material or args.output)
    else:
        globals()[args.action](args.stage, args.output, args.case)
