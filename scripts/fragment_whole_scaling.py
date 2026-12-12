"""PE150 whole-library controls with frozen physical truth and separate work counters."""

from __future__ import annotations

import argparse
import gzip
import json
from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import dataclass, replace
from hashlib import file_digest, sha256
from itertools import combinations, pairwise, product
from pathlib import Path
from time import perf_counter
from zlib import crc32

from pilot import reverse_complement
from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_stage4_join import join
from scripts.fragment_stage4_validation import solve_seeds

RANDOM_SEED = 58711
CASES = (
    "sparse_depth_20",
    "sparse_depth_2000",
    "sparse_depth_200000",
    "structure_0",
    "structure_1",
    "structure_2",
    "structure_4",
    "no_phase_bridge",
    "with_phase_bridge",
    "remote_shared_track",
)
GEOMETRY = replace(CONFIG, factor_registered_proofs=True)


def save(path, body):
    with path.open("x") as stream:
        json.dump(body, stream, indent=2, allow_nan=False)
        stream.write("\n")


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def visible_id(name):
    while crc32(name.encode("ascii")) % 8 == 0:
        name += "x"
    return name


@dataclass(frozen=True)
class Source:
    name: str
    template: int
    first: int
    second: int


@dataclass
class Fixture:
    templates: tuple[str, ...]
    sources: list[Source]
    copies: list[int]
    seeds: tuple[str, str]
    sites: tuple[int, ...]


def fixture(case):
    source, other = sequence_fixture(RANDOM_SEED)
    if case.startswith("sparse_depth_"):
        n = int(case.split("_")[-1])
        # Hold the two low-depth alternate starts fixed, while thickening only the trunk.
        positions = ((0, 80), (15, 85), (40, 100), (65, 135), (80, 155), (12, 82), (20, 90))
        labels = ("seed", "regular_0", "regular_1", "regular_2", "regular_3", "sparse_1", "sparse_2")
        sources = [
            Source(visible_id(label), int(i >= 5), *pos)
            for i, (label, pos) in enumerate(zip(labels, positions))
        ]
        alt = source[:50] + next(b for b in "ACGT" if b != source[50]) + source[51:]
        base, rest = divmod(n - 3, 4)
        return Fixture(
            (source, alt),
            sources,
            [1, *(base + (i < rest) for i in range(4)), 1, 1],
            ("seed", visible_id("regular_0")),
            (50,),
        )
    if case == "remote_shared_track":
        # The first 90 bases of the two seed fragments coincide, but their downstream flanks differ.
        other_contig = (other + reverse_complement(other) + other)[:550]
        other_contig = other_contig[:100] + source[100:190] + other_contig[190:]
        positions = ((100, 180), (80, 155), (120, 190), (135, 200))
        sources = [
            Source(visible_id(f"remote_{genome}_{i}"), genome, *pos)
            for genome in range(2)
            for i, pos in enumerate(positions)
        ]
        return Fixture(
            (source, other_contig),
            sources,
            [1] * 8,
            (visible_id("remote_0_0"), visible_id("remote_1_0")),
            (),
        )

    labeled = case in ("no_phase_bridge", "with_phase_bridge")
    sites = (
        (150, 450)
        if labeled
        else {0: (), 1: (150,), 2: (150, 450), 4: (150, 154, 446, 450)}[int(case.split("_")[-1])]
    )
    left, right = list(source), list(source)
    for site in sites:
        left[site] = "A" if labeled else source[site]
        right[site] = "G" if labeled else next(b for b in "ACGT" if b != source[site])
    sources = [Source("seed", 0, 200, 280)]
    for genome, group in enumerate(("a", "g")):
        for i, pos in enumerate(((140, 210), (145, 225), (270, 360), (295, 380))):
            sources.append(Source(visible_id(f"{group}_{i}"), genome, *pos))
    if case != "no_phase_bridge":
        sources.extend([Source("link_1", 1, 139, 377), Source("link_2", 1, 145, 383)])
    copies = [1] * len(sources)
    if not labeled:
        # The seed is unique, and duplicates cannot manufacture independent paired starts.
        for i in range(2000 - len(copies)):
            copies[1 + i % (len(copies) - 1)] += 1
    return Fixture(("".join(left), "".join(right)), sources, copies, ("seed", "a_0"), sites)


def rows_for(panel):
    for source, count in zip(panel.sources, panel.copies, strict=True):
        observation = paired(
            panel.templates[source.template], source.name, (source.first, source.second)
        )
        for i in range(count):
            name = visible_id(f"{source.name}.copy{i:06d}") if i else source.name
            yield source, replace(observation, pair_id=name)


def material(folder, case):
    if folder.exists():
        raise FileExistsError(folder)
    folder.mkdir(parents=True)
    panel = fixture(case)
    t0 = perf_counter()
    with ExitStack() as stack:
        fastqs = [
            stack.enter_context(
                gzip.GzipFile(
                    filename=str(folder / f"raw-{i}.fq.gz"), mode="wb", compresslevel=1, mtime=0
                )
            )
            for i in (1, 2)
        ]
        for _, row in rows_for(panel):
            for file, mate, seq, qual in zip(
                fastqs, (1, 2), (row.r1, row.r2), (row.q1, row.q2), strict=True
            ):
                file.write(f"@{row.pair_id}/{mate}\n{seq}\n+\n{qual}\n".encode())
    save(
        folder / "material.json",
        {
            "case": case,
            "seeds": panel.seeds,
            "copies": panel.copies,
            "sources": [vars(s) for s in panel.sources],
            "sites": panel.sites,
            "raw_pairs": sum(panel.copies),
            "material_seconds": perf_counter() - t0,
            "mate_sha256": [digest(folder / f"raw-{i}.fq.gz") for i in (1, 2)],
        },
    )


def normalized_window(window):
    """Biological decision fields, with observations in deterministic order."""

    def placements(key):
        return {
            n: sorted((tuple(o["starts"]), o["reversed"]) for o in rec["options"])
            for rec in window.get(key, [])
            for n in rec["ids"]
        }

    return {
        "status": window["status"],
        "minimum_paths": window.get("minimum_paths"),
        "branch_sites": sorted(window.get("branch_sites_independent_starts", [])),
        "supported": placements("supported"),
        "candidates": placements("candidates"),
    }


def join_summary(result):
    allocations = []
    for a in result.get("allocations", []):
        phases = []
        for p in a["phases"]:
            opts = [
                sorted("".join(path) for path in option["paths"])
                for option in p["options"]
                if not option["contradicted_by"]
            ]
            phases.append(
                {"sites": list(p["sites"]), "paths": sorted(opts), "bridge_count": len(p["bridge_ids"])}
            )
        allocations.append(
            {
                "physical_owners": len(a["owners"]),
                "phases": phases,
                "sites_observed": a["shared_observed_sites"],
            }
        )
    return {
        "status": result["status"],
        "frames": [list(f) for f in result["frames"]],
        "allocations": allocations,
        "work": result.get("work", {}),
    }


def truth_placements(panel, rows, seed_name):
    """Enumerate PE150 layouts in either orientation at this seed-defined locus."""
    seed = next(s for s in panel.sources if s.name == seed_name)
    plausible_templates = (
        (panel.templates[seed.template],) if seed_name.startswith("remote_") else panel.templates
    )
    results = {}
    for n, r in rows.items():
        found = set()
        for template in plausible_templates:
            for swapped, first, second in (
                (False, r.r1, reverse_complement(r.r2)),
                (True, r.r2, reverse_complement(r.r1)),
            ):
                firsts = [i for i in range(len(template) - 149) if template.startswith(first, i)]
                lasts = [i for i in range(len(template) - 149) if template.startswith(second, i)]
                found.update(
                    ((i - seed.first, j - seed.first), swapped)
                    for i, j in product(firsts, lasts)
                    if GEOMETRY.minimum_insert <= j - i + 150 <= GEOMETRY.maximum_insert
                )
        results[n] = found
    return results


def expected_phase(linked):
    allowed = set()
    for pair in combinations(("AA", "AG", "GA", "GG"), 2):
        if all({s[i] for s in pair} == {"A", "G"} for i in (0, 1)) and (not linked or "GG" in pair):
            allowed.add(tuple(sorted(pair)))
    return sorted(map(list, allowed))


def full_oracle(case):
    panel = fixture(case)
    rows = {r.pair_id: r for _, r in rows_for(panel)}
    windows = solve_seeds(panel.seeds, rows, GEOMETRY)
    summaries = {n: normalized_window(w) for n, w in windows.items()}
    discrepancies = []
    for n, w in summaries.items():
        allowed = truth_placements(panel, rows, n)
        for owner, choices in w["supported"].items():
            for pose in choices:
                if pose not in allowed[owner]:
                    discrepancies.append([n, owner, pose])
    result = join(
        windows[panel.seeds[0]],
        windows[panel.seeds[1]],
        rows,
        overlap=GEOMETRY.overlap,
        require_reciprocal_seed_placements=True,
    )
    joint = join_summary(result)
    summary = {"windows": summaries, "joint": joint, "supported_off_template": discrepancies}
    if case in ("no_phase_bridge", "with_phase_bridge"):
        oracle = expected_phase(case == "with_phase_bridge")
        phases = [p for a in joint["allocations"] for p in a["phases"] if p["sites"] == [-50, 250]]
        summary.update(
            expected_phase=oracle,
            phase_oracle_matched=bool(phases) and all(p["paths"] == oracle for p in phases),
        )
    return summary


def index_case(folder, cutadapt, index_name):
    from scripts.fragment_whole_index import WholeIndex, build_index

    started = perf_counter()
    paths = [folder / f"raw-{i}.fq.gz" for i in (1, 2)]
    manifest = build_index(*paths, folder / index_name, cutadapt=cutadapt)
    built = perf_counter()
    panel = fixture(folder.name)
    expected_ids = {row.pair_id for _, row in rows_for(panel)}
    manifest_file = folder / index_name / "manifest.json"
    with WholeIndex(folder / index_name) as index:
        observed = {r.pair_id for r in index.iter_rows()}
        if observed != expected_ids:
            raise ValueError(
                f"Raw physical IDs missing/added for {folder.name}: {len(expected_ids - observed)}/{len(observed - expected_ids)}"
            )
        expected_groups = {(r.r1, r.r2) for _, r in rows_for(panel)}
        observed_groups = {tuple(index.group_sequences(g)) for g in index.iter_groups()}
        if expected_groups != observed_groups:
            raise ValueError("Indexed sequences disagree with original molecules")
        observed_sizes = sorted(index.group_size(g) for g in index.iter_groups())
        query_comparisons = 0
        for k in (25, 38):

            def words(pair, word_length):
                return {
                    raw[i : i + word_length]
                    for read in pair
                    for raw in (read, reverse_complement(read))
                    for i in range(len(raw) - word_length + 1)
                }

            owners = {g: words(index.group_sequences(g), k) for g in index.iter_groups()}
            for source, query_words in owners.items():
                retrieved = set(index.lookup_groups(index.group_sequences(source), k=k))
                expected = {g for g, keys in owners.items() if query_words & keys}
                if retrieved != expected:
                    raise ValueError(f"Exhaustive exact overlap mismatch: {folder.name=} {source=} {k=}")
                query_comparisons += 1
    return {
        "case": folder.name,
        "library_pairs": len(observed),
        "different_sequence_groups": len(observed_groups),
        "group_sizes": observed_sizes,
        "all_physical_ids_match": True,
        "exact_group_queries_checked": query_comparisons,
        "build_or_verify_full_index_seconds": built - started,
        "independent_index_inventory_seconds": perf_counter() - built,
        "manifest": manifest,
        "manifest_sha256": digest(manifest_file) if manifest_file.is_file() else None,
    }


def object_hash(obj):
    return sha256(json.dumps(obj, separators=(",", ":")).encode()).hexdigest()


def members_by_provenance(index):
    groups = defaultdict(set)
    for g in index.iter_groups():
        for row in index.group_rows(g):
            groups[g, object_hash((row.q1, row.q2))].add(row.pair_id)
    return groups


def expand_roles(role_fields, task, groups, *, skip_seed):
    """Independently recover physical membership using the published aliases and actual index rows."""
    fields = role_fields.copy()
    for alias in task["molecules"]:
        ids = groups[alias["index_group"], alias["quality_key"]]
        representatives = set(alias["representative_ids"])
        if alias["physical_count"] != len(ids) or not representatives <= ids:
            raise ValueError("Published membership disagrees with physical paired FASTQ index")
        if task.get("representation") == "full_physical_rows":
            continue
        roles = representatives - {task["seed"]} if skip_seed else representatives
        profile = [fields.get(role) for role in roles]
        if len(ids) <= len(representatives):
            continue
        if not profile or any(other != profile[0] for other in profile):
            raise ValueError("Cannot propagate an inconsistent role allocation")
        if profile[0] is not None:
            for name in ids - representatives:
                fields[name] = profile[0]
    return fields


def source_alleles(panel, seed):
    """Read both 150-base ends at the frozen source coordinates, count one vote per fragment."""
    counts = {}
    for site in panel.sites:
        bases = Counter()
        starts = defaultdict(set)
        for src, count in zip(panel.sources, panel.copies, strict=True):
            observed = src.first <= site < src.first + 150 or src.second <= site < src.second + 150
            if observed:
                base = panel.templates[src.template][site]
                bases[base] += count
                starts[base].add((src.first - seed.first, src.second - seed.first))
        counts[site - seed.first] = (dict(bases), {base: sorted(v) for base, v in starts.items()})
    return counts


def audit_window(task, panel, groups, old):
    if not task.get("window"):
        return {"status": task["status"], "reason": task.get("reason"), "success": False}
    w = task["window"]
    seed = next(s for s in panel.sources if s.name == task["seed"])
    branch_expected = sorted(i - seed.first for i in panel.sites)
    summary = normalized_window(w)
    matched = {}
    sizes = {}
    for field in ("candidates", "supported"):
        roles = summary[field]
        all_ids = expand_roles(roles, task, groups, skip_seed=True)
        summary[field] = all_ids
        sizes[field] = {
            "physical_ids": len(all_ids),
            "role_ids": len(roles),
            "role_placements": sum(map(len, roles.values())),
            "physical_placements": sum(map(len, all_ids.values())),
        }
        if old:
            matched[field] = json.loads(json.dumps(all_ids)) == old[field]
    if old:
        all_rows = {r.pair_id: r for _, r in rows_for(panel)}
        exhaustive = truth_placements(panel, all_rows, task["seed"])
        matched["all_template_feasible_physical_placements"] = all(
            set(summary["supported"].get(name, ())) == poses
            for name, poses in exhaustive.items()
            if name != task["seed"]
        )
        for key in ("status", "branch_sites", "minimum_paths"):
            matched[key] = summary[key] == old[key]
    physical_counts = w.get("physical_counts", {})
    exact_window_counts = (
        physical_counts.get("candidates_excluding_seed") == sizes["candidates"]["physical_ids"]
        and physical_counts.get("supported") == sizes["supported"]["physical_ids"] + 1
    )
    projected = set().union(*(groups[a["index_group"], a["quality_key"]] for a in task["molecules"]))
    alleles = {}
    reported = {entry["site"]: entry for entry in w["allele_support"]}
    for site, (counts, starts) in source_alleles(panel, seed).items():
        entry = reported.get(site, {})
        actual = entry.get("fixed_physical_molecules", {})
        obtained = {
            base: sorted(map(tuple, coordinates))
            for base, coordinates in entry.get("high_quality_paired_starts", {}).items()
        }
        alleles[site] = {
            "expected_counts": counts,
            "reported_counts": actual,
            "physical_counts_match": counts == actual,
            "independent_starts_match": starts == obtained,
        }
    sparse = []
    if panel.sites == (50,):
        point = branch_expected[0]
        alt = panel.templates[1][50]
        calls = next((call for call in w["allele_support"] if call["site"] == point), {})
        expected_starts = sorted(
            (s.first - seed.first, s.second - seed.first) for s in panel.sources if s.template == 1
        )
        observed_starts = sorted(map(tuple, calls.get("high_quality_paired_starts", {}).get(alt, [])))
        sparse = {
            "base": alt,
            "site": point,
            "starts": observed_starts,
            "expected_starts": expected_starts,
            "two_raw_singletons": all(
                s.name in summary["supported"] for s in panel.sources if s.template == 1
            ),
            "confirmed": alt in calls.get("confirmed", ()),
            "physical_support_reported": calls.get("fixed_physical_molecules"),
        }
    success = (
        summary["status"] == "bounded_complete"
        and summary["branch_sites"] == branch_expected
        and summary["minimum_paths"] == (2 if branch_expected else 1)
        and exact_window_counts
        and len(projected) == sum(panel.copies)
        and all(matched.values())
        and all(a["physical_counts_match"] and a["independent_starts_match"] for a in alleles.values())
        and (
            not sparse
            or sparse["starts"] == sparse["expected_starts"]
            and sparse["confirmed"]
            and sparse["two_raw_singletons"]
        )
    )
    return {
        "status": task["status"],
        "minimum_paths": summary["minimum_paths"],
        "branch_sites": summary["branch_sites"],
        "expected_sites": branch_expected,
        "sparse": sparse,
        "representation": task["representation"],
        "indexed_physical_members": len(projected),
        "placements": sizes,
        "equivalence_to_full_pool": matched,
        "public_placement_totals_match": exact_window_counts,
        "public_placement_totals": physical_counts,
        "raw_allele_count_audit": alleles,
        "reported_allele_evidence": w["allele_support"],
        "shape_and_proof_work": w["fragment_evidence"]["work"],
        "work": task["work"],
        "timings": task.get("timings"),
        "success": success,
    }


def audit_phase(panel, anchor, phase):
    """All possible two-path matchings, filtered by direct physical observations of both sites."""
    site_i, site_j = (i + anchor.first for i in phase["sites"])
    base_i = sorted({s[site_i] for s in panel.templates})
    base_j = sorted({s[site_j] for s in panel.templates})
    bridges = set()
    links = set()
    for src, row in rows_for(panel):
        if all(
            any(start <= i < start + 150 for start in (src.first, src.second)) for i in (site_i, site_j)
        ):
            bases = panel.templates[src.template]
            links.add(bases[site_i] + bases[site_j])
            bridges.add(row.pair_id)
    expected_paths = []
    for ordering in (base_j, list(reversed(base_j))):
        pairing = sorted("".join(pair) for pair in zip(base_i, ordering, strict=True))
        if links <= set(pairing):
            expected_paths.append(pairing)
    expected_paths.sort()
    actual_paths = sorted(
        sorted("".join(path) for path in option["paths"])
        for option in phase["options"]
        if not option["contradicted_by"]
    )
    return expected_paths == actual_paths, bridges


def source_fingerprints():
    files = (
        "fragment_whole_inference.py",
        "fragment_whole_index.py",
        "fragment_whole_index.cpp",
        "fragment_whole_qc.py",
        "fragment_whole_scaling.py",
        "fragment_integrated_local.py",
        "fragment_pair_frontier.py",
        "fragment_stage4_join.py",
        "fragment_trunk_links.py",
        "fragment_placed_quality.py",
        "fragment_strand_shape.py",
    )
    return {name: digest(Path(__file__).with_name(name)) for name in files}


def run_engine(folder, index_name, frozen_sources):
    from scripts.fragment_whole_index import WholeIndex
    from scripts.fragment_whole_inference import (
        infer_pair,
        infer_seed,
        iter_physical_ids,
        iter_seed_tasks,
    )

    if source_fingerprints() != frozen_sources:
        raise RuntimeError("Inference, index or benchmark source changed during replay")
    panel = fixture(folder.name)
    oldpath = folder / "full-pool-oracle.json"
    old = json.loads(oldpath.read_bytes()) if oldpath.exists() else {}
    with WholeIndex(folder / index_name) as ix:
        start = perf_counter()
        nomination = list(iter_seed_tasks(ix, GEOMETRY))
        nomination_s = perf_counter() - start
        nom = {
            "seconds": nomination_s,
            "input_physical": sum(r["physical_members"] for r in nomination),
            "eligible_physical": sum(r["eligible_members"] for r in nomination),
            "groups": len(nomination),
            "morphology_status": dict(Counter(r["morphology_status"] for r in nomination)),
            "eligible_groups": sum(bool(r["seed"]) for r in nomination),
        }
        start = perf_counter()
        tasks = [infer_seed(ix, seed, GEOMETRY) for seed in panel.seeds]
        solve_s = perf_counter() - start
        start = perf_counter()
        joined = infer_pair(ix, *tasks, GEOMETRY)
        join_s = perf_counter() - start
        start = perf_counter()
        matched_rows = 0
        for (_, expected_row), actual_row in zip(rows_for(panel), ix.iter_rows(), strict=True):
            if expected_row != actual_row:
                raise ValueError(
                    f"Physical identity, paired sequence or quality mismatch at {expected_row.pair_id}"
                )
            matched_rows += 1
        groups = members_by_provenance(ix)
        windows = {
            t["seed"]: audit_window(t, panel, groups, old.get("windows", {}).get(t["seed"]))
            for t in tasks
        }
        joint = join_summary(joined)
        paired_members_match = phase_ids_match = phase_paths_match = True
        phase_audits = []
        anchor = next(s for s in panel.sources if s.name == panel.seeds[0])
        for alloc, item in zip(joined["allocations"], joint["allocations"], strict=True):
            owners = alloc["owners"]
            physical = expand_roles(owners, tasks[0], groups, skip_seed=False)
            for name, value in expand_roles(owners, tasks[1], groups, skip_seed=False).items():
                if name in physical and value != physical[name]:
                    raise ValueError("Physical molecule given incompatible joint ownership")
                physical[name] = value
            all_library_ids = set().union(*groups.values())
            item.update(role_owners=len(owners), physical_owners=len(physical))
            published_owners = list(iter_physical_ids(ix, alloc.get("physical_owners", [])))
            paired_members_match &= set(published_owners) == all_library_ids and len(
                published_owners
            ) == len(all_library_ids) == alloc.get("physical_owner_count")
            for phase in alloc["phases"]:
                paths_match, true_bridges = audit_phase(panel, anchor, phase)
                published_bridges = list(iter_physical_ids(ix, phase["physical_bridges"]))
                this_bridge_match = (
                    len(published_bridges) == len(true_bridges) == phase["physical_bridge_count"]
                    and set(published_bridges) == true_bridges
                )
                phase_ids_match &= this_bridge_match
                phase_paths_match &= paths_match
                phase_audits.append(
                    {
                        "sites": phase["sites"],
                        "expected_bridge_molecules": len(true_bridges),
                        "published_bridge_molecules": len(published_bridges),
                        "path_alternatives_match": paths_match,
                        "bridge_ids_match": this_bridge_match,
                    }
                )
            if set(physical) != all_library_ids:
                raise ValueError("Joint physical IDs differ from complete indexed FASTQ IDs")
        remote = folder.name == "remote_shared_track"
        expected_status = "unresolved" if remote else "joined"
        expected_frame = (
            []
            if remote
            else [
                [
                    next(s.first for s in panel.sources if s.name == panel.seeds[1])
                    - next(s.first for s in panel.sources if s.name == panel.seeds[0]),
                    False,
                ]
            ]
        )
        correct_joint = joint["status"] == expected_status and joint["frames"] == expected_frame
        correct_owners = remote or (
            bool(joint["allocations"])
            and all(a["physical_owners"] == sum(panel.copies) for a in joint["allocations"])
        )
        phase_count = len(panel.sites) * (len(panel.sites) - 1) // 2
        correct_phase_count = all(len(a["phases"]) == phase_count for a in joint["allocations"])
        joint_matches = {}
        if old:
            for key in ("frames", "status"):
                joint_matches[key] = joint[key] == old["joint"][key]
            normalized = [
                {k: v for k, v in a.items() if k != "role_owners"} for a in joint["allocations"]
            ]
            joint_matches["allocations"] = normalized == old["joint"]["allocations"]
            if "expected_phase" in old:
                joint_matches["exhaustive_haplotype_pairs"] = bool(normalized) and all(
                    p["paths"] == old["expected_phase"] for a in normalized for p in a["phases"]
                )
        passed = (
            nom["input_physical"] == sum(panel.copies)
            and all(w["success"] for w in windows.values())
            and correct_joint
            and correct_owners
            and correct_phase_count
            and all(joint_matches.values())
            and paired_members_match
            and phase_ids_match
            and phase_paths_match
        )
        implementation = ix.manifest["implementation"]
        if (
            source_fingerprints() != frozen_sources
            or implementation["native_sha256"] != frozen_sources["fragment_whole_index.cpp"]
            or implementation["qc_sha256"] != frozen_sources["fragment_whole_qc.py"]
        ):
            raise RuntimeError("Runtime sources or material index provenance changed")
        return {
            "index_manifest_sha256": digest(folder / index_name / "manifest.json"),
            "paired_fastq_sha256": [entry["sha256"] for entry in ix.manifest["inputs"]],
            "case": folder.name,
            "success": passed,
            "raw_physical_rows_verified": matched_rows,
            "nomination": nom,
            "windows": windows,
            "joint": joint,
            "joint_science_checks": {
                "frame": correct_joint,
                "physical_ids": correct_owners,
                "phase_count": correct_phase_count,
                "full_pool": joint_matches,
                "published_owner_ids": paired_members_match,
                "exhaustive_phases": phase_audits,
            },
            "timed_seconds": {
                "two_fixed_seed_windows": solve_s,
                "reciprocal_join": join_s,
                "independent_membership_and_science_audit": perf_counter() - start,
            },
            "sources": frozen_sources,
        }


def summarize(directory, run, index_name):
    cases = {}
    depth_profiles = []
    all_sources = []
    provenance_verified = True
    structure_transitions = []
    structure_phase_counts = []
    for case in CASES:
        folder = directory / case
        report_path = folder / (run + ".json")
        report = json.loads(report_path.read_bytes())
        indexed = json.loads((folder / (index_name + "-benchmark.json")).read_bytes())
        manifest = indexed["manifest"]
        stages = manifest["stages"]
        all_sources.append(report["sources"])
        provenance_verified &= (
            report["index_manifest_sha256"] == indexed["manifest_sha256"]
            and report["paired_fastq_sha256"] == require_fastq_receipt(folder)["mate_sha256"]
        )
        data = {
            "success": report["success"],
            "physical_pairs": manifest["counts"]["analysis_ready"],
            "index_groups": manifest["counts"]["sequence_groups"],
            "postings": manifest["counts"]["postings"],
            "index_bytes": sum(v["bytes"] for v in manifest["files"].values()),
            "qc_and_index": stages,
            "exact_group_queries": indexed["exact_group_queries_checked"],
            "nomination": report["nomination"],
            "joint_status": report["joint"]["status"],
            "joint_work": report["joint"]["work"],
            "timed_seconds": report["timed_seconds"],
            "receipt_sha256": digest(report_path),
            "index_manifest_sha256": indexed["manifest_sha256"],
            "windows": {},
            "phase_counts": [],
        }
        for seed, window in report["windows"].items():
            if "work" not in window:
                data["windows"][seed] = {"status": window["status"]}
                continue
            work = window["work"]
            data["windows"][seed] = {
                "branches": window["branch_sites"],
                "minimum_paths": window["minimum_paths"],
                "status": window["status"],
                "raw_physical_rows_read": work["physical_rows_read"],
                "structural_work": {
                    key: work[key]
                    for key in (
                        "global_queries",
                        "sequence_groups",
                        "quality_classes",
                        "inference_role_rows",
                        "path_transitions",
                        "paired_proof_operations",
                    )
                },
                "shape_and_proof": window["shape_and_proof_work"],
                "candidate_roles": window["placements"]["candidates"]["role_placements"],
                "timings": window["timings"],
            }
        for alloc in report["joint"]["allocations"]:
            data["phase_counts"].append(len(alloc["phases"]))
        cases[case] = data
        if case.startswith("sparse_depth_"):
            depth_profiles.append(
                [
                    (
                        window.get("structural_work"),
                        window.get("shape_and_proof"),
                        window.get("candidate_roles"),
                    )
                    for window in data["windows"].values()
                ]
                + [data["joint_work"], data["postings"]]
            )
        if case.startswith("structure_"):
            w = data["windows"]["seed"]
            structure_transitions.append(w.get("structural_work", {}).get("path_transitions", -1))
            structure_phase_counts.append(data["phase_counts"])
    frozen = directory / "preregistration.md"
    checks = {
        "one_runtime_source_set": all(item == all_sources[0] for item in all_sources),
        "all_receipts_bind_exact_raw_and_index": provenance_verified,
        "all_scientific_and_physical_checks": all(v["success"] for v in cases.values()),
        "fixed_structure_invariant_both_seed_windows_and_join": all(
            p == depth_profiles[0] for p in depth_profiles
        ),
        "fixed_depth_structure_increases_path_transitions": all(
            b > a for a, b in pairwise(structure_transitions)
        ),
        "fixed_depth_phase_counts_track_branch_pairs": structure_phase_counts == [[0], [0], [1], [6]],
        "preregistration_verified": digest(frozen)
        == "5f1961aef0e917aa3dce75aff15db1059caeadbc66ed35836d9795642d650205",
    }
    return {
        "success": all(checks.values()),
        "checks": checks,
        "sources": all_sources[0],
        "cases": cases,
        "run": run,
        "preregistration_sha256": digest(frozen),
        "scope": "Fixed PE150, exact repeated paired sequences and qualities at frozen staggered starts; "
        "two fixed seed windows per library. No all-seed, arbitrary-quality or arbitrary-start scaling claim.",
    }


def require_fastq_receipt(folder):
    metadata = json.loads((folder / "material.json").read_text())
    if [digest(folder / f"raw-{mate}.fq.gz") for mate in (1, 2)] != metadata["mate_sha256"]:
        raise ValueError(f"Raw controls changed: {folder}")
    return metadata


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("materials", "full-oracle", "index", "engine", "summary"))
    cli.add_argument("directory", type=Path)
    cli.add_argument("--cutadapt")
    cli.add_argument("--case", choices=CASES, action="append")
    cli.add_argument("--engine-run", default="engine-v1")
    cli.add_argument("--index-name", default="index")
    args = cli.parse_args()
    cases = args.case or CASES
    if args.action == "index" and not args.cutadapt:
        cli.error("--cutadapt is required for index")
    if args.action == "materials":
        for case in cases:
            material(args.directory / case, case)
    elif args.action == "summary":
        if args.case:
            cli.error("summary requires all preregistered cases")
        summary = summarize(args.directory, args.engine_run, args.index_name)
        save(args.directory / (args.engine_run + "-summary.json"), summary)
        if not summary["success"]:
            raise SystemExit(1)
    elif args.action == "engine":
        success = True
        frozen_sources = source_fingerprints()
        for case in cases:
            folder = args.directory / case
            require_fastq_receipt(folder)
            result = run_engine(folder, args.index_name, frozen_sources)
            save(folder / (args.engine_run + ".json"), result)
            print(case, result["success"], flush=True)
            success &= result["success"]
        if not success:
            raise SystemExit(1)
    elif args.action == "index":
        for case in cases:
            folder = args.directory / case
            require_fastq_receipt(folder)
            save(
                folder / (args.index_name + "-benchmark.json"),
                index_case(folder, args.cutadapt, args.index_name),
            )
    else:
        for case in ("sparse_depth_20", "no_phase_bridge", "with_phase_bridge", "remote_shared_track"):
            if case in cases:
                save(args.directory / case / "full-pool-oracle.json", full_oracle(case))


if __name__ == "__main__":
    main()
