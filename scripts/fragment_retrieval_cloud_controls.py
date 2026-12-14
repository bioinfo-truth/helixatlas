"""Frozen PE150 retrieval controls with independent raw-pair, owner and coordinate truth."""

from __future__ import annotations

import argparse
import gzip
import json
from collections import Counter
from contextlib import ExitStack
from dataclasses import dataclass, replace
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random
from time import perf_counter

from pilot import reverse_complement
from scripts.fragment_context_morphology_synthetic import paired
from scripts.fragment_whole_index import WholeIndex, build_index
from scripts.fragment_whole_scaling import GEOMETRY, digest, save, visible_id

OUTPUT = Path("/Volumes/Data/helixatlas_data/retrieval_cloud_630_v1/controls")
PROTOCOL = "403567dbc190802cc1ecde624cc75dc1e85f38330fcf6586b8dec07392242062"
CASES = ("small_16", "rich_1089", "deep_200000", "foreign_1089")
FLANK_CASES = ("no_right_38", "measured_two_flanks")
FLANK_PROTOCOL = "b86331dca277008f44a629bf8203312e59d31c37f8615fe8587a15b019f536fc"
REPEAT = Path("/Volumes/Data/helixatlas_data/production_m4_594_v1/controls/repeated-locus-supplement")


@dataclass
class Family:
    origin: str
    starts: tuple[int, int] | None
    r1: str
    r2: str
    copies: int = 1

    @property
    def key(self):
        return sha256((self.r1 + self.r2).encode()).hexdigest()

    def name(self, copy=0):
        return visible_id("PE" + sha256(f"{self.key}/{copy}".encode()).hexdigest()[:22])


def panel(case):
    if case not in CASES:
        raise ValueError(case)
    rng = Random(735193)
    letters = lambda n: "".join(rng.choices("ACGT", k=n))
    raw = letters(640)
    hap = [raw[:110] + b + raw[111:] for b in "AG"]
    dense = case in ("rich_1089", "deep_200000")
    lefts = tuple(range(40, 73)) if dense else (40, 48, 56, 64)
    rights = tuple(range(128, 161)) if dense else (128, 136, 144, 152)
    families = []
    for a, b in product(lefts, rights):
        row = paired(hap[0], "", (a, b))
        families.append(Family("A", (a, b), row.r1, row.r2))
    trunk_n = len(families)
    for a, b in ((49, 134), (61, 148)):
        row = paired(hap[1], "", (a, b))
        families.append(Family("G", (a, b), row.r1, row.r2))
    for _ in range(1089 if case == "foreign_1089" else 1):
        span = 50 if case == "foreign_1089" else 90
        start = 80
        remote = letters(350)
        remote = remote[:35] + hap[0][start : start + span] + remote[35 + span :]
        row = paired(remote, "", (0, 190))
        families.append(Family("foreign", None, row.r1, row.r2))
    if case == "deep_200000":
        n, tail = divmod(200000 - len(families), trunk_n)
        for i, f in enumerate(families[:trunk_n]):
            f.copies += n + (i < tail)
    seed = next(f for f in families if f.origin == "A" and f.starts == (56, 144))
    families.sort(key=lambda f: f.key)
    if len({f.key for f in families}) != len(families):
        raise ValueError("Duplicate underlying PE sequence")
    return hap, seed, families


def occurrences(text, raw):
    return [i for i in range(len(text) - len(raw) + 1) if text.startswith(raw, i)]


def placed(haps, f, frame, cfg=GEOMETRY):
    """Every feasible physical PE placement on either planted local strand."""
    poses = set()
    for hap in haps:
        for reverse, arm1, arm2 in (
            (False, f.r1, reverse_complement(f.r2)),
            (True, f.r2, reverse_complement(f.r1)),
        ):
            for a, b in product(occurrences(hap, arm1), occurrences(hap, arm2)):
                if (
                    a <= b
                    and cfg.minimum_insert <= 150 + b - a <= cfg.maximum_insert
                    and (not cfg.allowed_inserts or 150 + b - a in cfg.allowed_inserts)
                ):
                    poses.add((a - frame, b - frame, reverse))
    return sorted(poses)


def canonical_words(raw, k):
    return {min(w, reverse_complement(w)) for i in range(len(raw) - k + 1) if (w := raw[i : i + k])}


def write_raw(paths, families):
    start = perf_counter()
    with ExitStack() as stack:
        handles = [
            stack.enter_context(gzip.GzipFile(filename=str(p), mode="wb", compresslevel=1, mtime=0))
            for p in paths
        ]
        for f in families:
            for n in range(f.copies):
                ident = f.name(n)
                for i, (out, seq) in enumerate(zip(handles, (f.r1, f.r2), strict=True), 1):
                    out.write(f"@{ident}/{i}\n{seq}\n+\n{'D' * 150}\n".encode())
    return perf_counter() - start


def summarize_material(case, directory, cutadapt, designed=None):
    directory.mkdir()
    hap, seed, families = panel(case) if designed is None else designed
    paths = [directory / f"raw-{i}.fq.gz" for i in (1, 2)]
    write_s = write_raw(paths, families)
    meta = build_index(*paths, directory / "index-v2", cutadapt=cutadapt)
    seedwords = canonical_words(seed.r1, 38) | canonical_words(seed.r2, 38)
    rows = []
    with WholeIndex(directory / "index-v2") as ix:
        if len(ix) != sum(f.copies for f in families):
            raise ValueError(f"QC altered designed pair count {case}: {meta['counts']}")
        if len(families) != meta["counts"]["sequence_groups"]:
            raise ValueError("Paired group count changed")
        for f in families:
            g = ix.group_for_id(f.name())
            if ix.group_sequences(g) != (f.r1, f.r2):
                raise ValueError("Sequence identity changed")
            actual = sha256()
            for i, r in enumerate(ix.group_rows(g)):
                if r.pair_id != f.name(i) or r.q1 != "D" * 150 or r.q2 != "D" * 150:
                    raise ValueError("Physical ID / quality catalog changed")
                actual.update((r.pair_id + "\n").encode())
            if i + 1 != f.copies:
                raise ValueError("Wrong group multiplicity")
            # Compute each arm independently so a single foreign anchor cannot create paired support.
            matched = [bool(canonical_words(arm, 38) & seedwords) for arm in (f.r1, f.r2)]
            poses = placed(hap, f, 56)
            if bool(poses) != (f.origin != "foreign"):
                raise ValueError("Coincidental planted placement")
            if f.origin == "foreign" and matched != [True, False]:
                raise ValueError("Foreign challenge does not have exactly one common raw arm")
            rows.append(
                {
                    "group": g,
                    "key": f.key,
                    "origin": f.origin,
                    "copies": f.copies,
                    "reference_layouts": poses,
                    "starts": f.starts,
                    "first_owner": f.name(),
                    "raw_38_seed_arm_hits": matched,
                    "owner_stream_sha256": actual.hexdigest(),
                }
            )
    save(directory / "oracle.json", rows)
    receipt = {
        "case": case,
        "seed": seed.name(),
        "geometry": {
            "min_insert": GEOMETRY.minimum_insert,
            "max_insert": GEOMETRY.maximum_insert,
            "seed_R1_absolute": 56,
            "seed_R2_inward_absolute": 144,
        },
        "physical_pairs": sum(f.copies for f in families),
        "paired_groups": len(families),
        "raw_gen_wall_seconds": write_s,
        "recorded_index_stages": meta["stages"],
        "raw_sha256": [digest(p) for p in paths],
        "oracle_sha256": digest(directory / "oracle.json"),
        "index_manifest_sha256": digest(directory / "index-v2" / "manifest.json"),
        "physical_by_planted_source": {
            kind: sum(f.copies for f in families if f.origin == kind) for kind in ("A", "G", "foreign")
        },
        "groups_by_planted_source": dict(Counter(f.origin for f in families)),
        "seed_38_hit_groups": sum(any(r["raw_38_seed_arm_hits"]) for r in rows),
    }
    save(directory / "material.json", receipt)
    return receipt


def materials(root, cutadapt):
    if digest(root / "protocol.md") != PROTOCOL:
        raise ValueError("Protocol drift")
    dest = root / "materials"
    dest.mkdir()
    r = {c: summarize_material(c, dest / c, cutadapt) for c in CASES}
    old = REPEAT / "acceptance-final.json"
    save(
        dest / "bound.json",
        {
            "protocol": PROTOCOL,
            "material_receipts": {c: digest(dest / c / "material.json") for c in CASES},
            "repeat_index": digest(REPEAT / "index-v2" / "manifest.json"),
            "repeated_truth": digest(old),
        },
    )
    print({c: (v["physical_pairs"], v["paired_groups"]) for c, v in r.items()}, flush=True)


def visible_repeat_panel():
    rng = Random(650217)
    raw = "".join(rng.choices("ACGT", k=500))
    motif = "".join(rng.choices("ACGT", k=30))
    template = raw[:10] + (motif * 8)[:220] + raw[230:]
    cfg = replace(GEOMETRY, allowed_inserts=(165, 250))
    families = []
    for x, y, n in ((0, 100, 1), (2, 102, 1), (5, 105, 1), (25, 40, 4)):
        pe = paired(template, "", (x, y))
        families.append(Family("repeat" if n == 4 else "flank", (x, y), pe.r1, pe.r2, n))
    return template, cfg, families


def visible_repeat_materials(root, cutadapt):
    dest = root / "visible-repeat"
    if (
        digest(dest / "protocol.md")
        != "03b9bfceee296374ae4c55b02406ea2671a3824e7f7d540f029438982c5d44e4"
    ):
        raise ValueError("Repeats protocol changed")
    folder = dest / "materials"
    folder.mkdir()
    template, cfg, groups = visible_repeat_panel()
    paths = [folder / f"raw-{i}.fq.gz" for i in (1, 2)]
    write_raw(paths, groups)
    build_index(*paths, folder / "index-v2", cutadapt=cutadapt)
    with WholeIndex(folder / "index-v2") as ix:
        groups_truth = []
        for f in groups:
            g = ix.group_for_id(f.name())
            owners = list(ix.group_ids(g))
            if owners != [f.name(i) for i in range(f.copies)]:
                raise ValueError("Repeated-group owners lost")
            groups_truth.append({"group": g, "owners": owners, "poses": placed((template,), f, 0, cfg)})
    if set(groups_truth[-1]["poses"]) != {(25, 40, False), (55, 70, False)}:
        raise ValueError("The planted ambiguities are not the only true poses")
    save(
        folder / "truth.json",
        {
            "seed": groups[0].name(),
            "groups": groups_truth,
            "repeat_assignments": 2**4,
            "manifest_sha256": digest(folder / "index-v2" / "manifest.json"),
        },
    )


def twin_material(root, cutadapt):
    dest = root / "remote-twin"
    expected = "127b3389621a294889bedd5be65aba800dfab70dfdf6f7a8595a61d6882dddc3"
    if digest(dest / "protocol.md") != expected:
        raise ValueError("Twin protocol drift")
    folder = dest / "materials"
    folder.mkdir()
    _, seed, families = panel("small_16")
    twin = next(f for f in families if f.origin == "G" and f.starts == (49, 134))
    twin.copies = 2
    paths = [folder / f"raw-{i}.fq.gz" for i in (1, 2)]
    write_raw(paths, families)
    build_index(*paths, folder / "index-v2", cutadapt=cutadapt)
    prev = read_json(root / "materials" / "small_16" / "oracle.json")
    with WholeIndex(folder / "index-v2") as ix:
        g = ix.group_for_id(twin.name())
        if set(ix.group_ids(g)) != {twin.name(0), twin.name(1)} or len(ix) != 20:
            raise ValueError("Distinct twin physical owners missing")
        for r in prev:
            if r["group"] == g:
                r["copies"] = 2
                r["owner_stream_sha256"] = sha256(
                    "".join(n + "\n" for n in ix.group_ids(g)).encode()
                ).hexdigest()
    save(
        folder / "truth.json",
        {
            "index_manifest_sha256": digest(folder / "index-v2" / "manifest.json"),
            "protocol_sha256": expected,
            "seed": seed.name(),
            "sequence_feasible": prev,
            "literal_G_group": g,
            "locally_generated_id": twin.name(),
            "distally_generated_id": twin.name(1),
            "true_local_G_owners": 2,
            "all_G_compatible_owners": 3,
            "G_independent_start_pairs": 2,
        },
    )


def flank_panel(case):
    if case not in FLANK_CASES:
        raise ValueError(case)
    baseline, _, _ = panel("small_16")
    hap = [baseline[0][:286] + b + baseline[0][287:] for b in "AG"]
    starts = {"A": list(product((40, 48, 56, 64), (128, 136, 144, 152))), "G": [(49, 145), (61, 147)]}
    if case == "measured_two_flanks":
        for v in starts.values():
            v.extend(((55, 192), (60, 197)))
    families = []
    for base, locs in starts.items():
        for a, b in locs:
            row = paired(hap[base == "G"], "", (a, b))
            families.append(Family(base, (a, b), row.r1, row.r2))
    seed = next(f for f in families if f.origin == "A" and f.starts == (56, 144))
    return hap, seed, sorted(families, key=lambda f: f.key)


def observed_flanks(index, row, site):
    bases = set()
    left, right = set(), set()
    first, second = index.group_sequences(row["group"])
    for raw, start in ((first, row["starts"][0]), (reverse_complement(second), row["starts"][1])):
        if start <= site < start + len(raw):
            bases.add(raw[site - start])
        for i in range(len(raw) - 38 + 1):
            k = start + i
            if k + 38 <= site:
                left.add((k, raw[i : i + 38]))
            if k > site:
                right.add((k, raw[i : i + 38]))
    return bases, left, right


def bilateral_truth(index, truth, site):
    groups = {}
    eligible = {"A": set(), "G": set()}
    for r in truth:
        if not r["reference_layouts"]:
            continue
        b, l, h = observed_flanks(index, r, site)
        if b == {r["origin"]}:
            eligible[r["origin"]].add(r["group"])
            groups[r["group"]] = (tuple(r["starts"]), l, h)
    participants = {"A": set(), "G": set()}
    bilateral_group_pairs = []
    for a, g in product(sorted(eligible["A"]), sorted(eligible["G"])):
        x, l1, r1 = groups[a]
        y, l2, r2 = groups[g]
        if x == y or l1.isdisjoint(l2) or r1.isdisjoint(r2):
            continue
        participants["A"].add(a)
        participants["G"].add(g)
        bilateral_group_pairs.append((a, g))
    return {
        "eligible_allele_groups": {b: sorted(v) for b, v in eligible.items()},
        "bilateral_allele_groups": {b: sorted(v) for b, v in participants.items()},
        "n_bilateral_group_pairs": len(bilateral_group_pairs),
        "paired_group_ids_sha256": sha256(json.dumps(bilateral_group_pairs).encode()).hexdigest(),
        "independent_starts": {b: len({groups[g][0] for g in part}) for b, part in participants.items()},
        "qualifies": all(len({groups[g][0] for g in part}) >= 2 for part in participants.values()),
    }


def flank_material(root, cutadapt):
    output = root / "paired-flanks"
    if digest(output / "protocol.md") != FLANK_PROTOCOL:
        raise ValueError("Flank protocol changed")
    dest = output / "materials"
    dest.mkdir()
    r = {}
    for case in FLANK_CASES:
        folder = dest / case
        summarize_material(case, folder, cutadapt, flank_panel(case))
        with WholeIndex(folder / "index-v2") as ix:
            truth = bilateral_truth(ix, read_json(folder / "oracle.json"), 286)
        save(folder / "bilateral-truth.json", truth)
        r[case] = {
            "material": digest(folder / "material.json"),
            "bilateral_truth": digest(folder / "bilateral-truth.json"),
        }
    save(dest / "bound.json", r)


def legacy(root, run_id):
    from scripts.fragment_shared_atlas import SharedAtlas
    from scripts.fragment_whole_inference import infer_seed
    from scripts.fragment_whole_runstate import pack

    dest = root / run_id
    dest.mkdir()
    out = {}
    for case in (*CASES, "repeat", "visible-repeat"):
        config = GEOMETRY
        if case == "repeat":
            folder, seed = REPEAT, "seed"
        elif case == "visible-repeat":
            folder = root / case / "materials"
            _, config, groups = visible_repeat_panel()
            seed = groups[0].name()
        else:
            folder = root / "materials" / case
            seed = json.loads((folder / "material.json").read_bytes())["seed"]
        with WholeIndex(folder / "index-v2") as ix, SharedAtlas(ix, shape_pruning=True) as atlas:
            start = perf_counter()
            task = infer_seed(atlas, seed, config)
            elapsed = perf_counter() - start
        file = dest / (case + ".json.gz")
        pack(file, task)
        out[case] = {
            "status": task["status"],
            "reason": task.get("reason"),
            "branch_sites": (task.get("window") or {}).get("branch_sites_independent_starts"),
            "wall_seconds": elapsed,
            "scientific_record": digest(file),
        }
    save(dest / "manifest.json", out)


def read_json(path):
    return json.loads(Path(path).read_bytes())


def source_binding():
    from scripts import fragment_retrieval_cloud as engine

    engine_dir = Path(engine.__file__).resolve().parent
    engine_receipt = engine_dir.parent / "implementation.json"
    if engine_receipt.is_file():
        frozen = read_json(engine_receipt)
        for name, v in frozen["files"].items():
            if digest(engine_dir.parent / name) != v:
                raise ValueError("Frozen production payload drift")
        return {
            "frozen_engine_sha256": digest(engine_receipt),
            "fragment_retrieval_cloud.py": digest(engine_dir / "fragment_retrieval_cloud.py"),
            "controls_sha256": digest(Path(__file__)),
        }
    names = (
        "fragment_retrieval_cloud.py",
        "fragment_whole_index.py",
        "fragment_whole_index.cpp",
        "fragment_growth_engine.py",
    )
    return {
        **{name: digest(engine_dir / name) for name in names},
        **{
            name: digest(engine_dir / name)
            for name in ("fragment_retrieval_mate_masks.cpp", "fragment_retrieval_mate_masks.py")
            if (engine_dir / name).is_file()
        },
        "controls_sha256": digest(Path(__file__)),
    }


def layouts(group, field, seed_frame):
    return {
        (int(p["starts"][0]), int(p["starts"][1]), bool(p["flipped"]))
        for p in group.get(field, ())
        if p.get("frame", seed_frame) == seed_frame
    }


def audit_sparse(index, truth, output, site=54):
    item = next(
        (r for r in output.get("allele_support", ()) if r["frame"] == "paired" and r["site"] == site), {}
    )
    registered = sorted(item.get("conditional_alleles", ()))
    other_supported = [
        (r["frame"], r["site"], r["conditional_alleles"])
        for r in output.get("allele_support", ())
        if len(r["conditional_alleles"]) >= 2 and (r["frame"], r["site"]) != ("paired", site)
    ]
    details = {}
    passes = True
    for allele in "AG":
        target = [
            r
            for r in truth
            if r["origin"] == allele and any(a <= site + 56 < a + 150 for a in r["starts"])
        ]
        expected_starts = {tuple(r["reference_layouts"][0]) for r in target}
        expected_owners = {name for r in target for name in index.group_ids(r["group"])}
        reported = item.get("alleles", {}).get(allele, {})
        observed_starts = {tuple(p) for p in reported.get("high_quality_independent_starts", ())}
        names = []
        member_coords_correct = True
        group_truth = {z["group"]: z for z in target}
        for m in reported.get("members", ()):
            mem = (
                m["quality_membership"]
                if "quality_membership" in m
                else output["quality_classes"][m["quality_class_id"]]
            )
            if "physical_ids" in mem:
                ids = mem["physical_ids"]
            else:
                ids = [
                    r.pair_id
                    for r in index.group_rows(mem["group_id"])
                    if r.q1 == mem["q1"]
                    and r.q2 == mem["q2"]
                    and r.pair_id not in mem.get("excluded_ids", ())
                ]
            names.extend(ids)
            # One lookup per group suffices after checking every member via the original index class.
            group = m["group_id"] if m["group_id"] is not None else index.group_for_id(ids[0])
            target_group = group_truth.get(group)
            pose = (*m["starts"], bool(m["flipped"]))
            member_coords_correct &= bool(
                target_group
                and pose in map(tuple, target_group["reference_layouts"])
                and len(ids) == m["physical_count"]
                and m["conditional"]
                and m["origin_unresolved"]
            )
        owners_match = set(names) == expected_owners and len(names) == len(expected_owners)
        matches = (
            owners_match
            and observed_starts == expected_starts
            and member_coords_correct
            and reported.get("physical_count") == len(names)
            and reported.get("high_quality_count") == len(names)
        )
        details[allele] = {
            "owners_expected": len(expected_owners),
            "owners_reported": len(names),
            "actual_owners_sha256": sha256("\n".join(sorted(names)).encode()).hexdigest(),
            "owner_set_and_no_duplicate": owners_match,
            "independent_starts_expected": len(expected_starts),
            "independent_starts_reported": len(observed_starts),
            "start_sets_match": observed_starts == expected_starts,
            "all_witness_local_poses_match": member_coords_correct,
            "all_witnesses_match": matches,
        }
        if allele == "G":
            details[allele]["raw_ids"] = sorted(names)
            details[allele]["starts"] = sorted(observed_starts)
        passes &= matches
    return {
        "site": site,
        "candidate_alleles": item.get("candidate_alleles", []),
        "conditional_alleles": registered,
        "alleles": details,
        "all_conditional_allele_sites_elsewhere": other_supported,
        "candidate_mixed_sites": len(output.get("allele_support", ())),
        "checks": {
            "sparse_branch_supported": registered == ["A", "G"],
            "raw_owner_ids_and_starts_correct": passes,
            "support_conditioned_on_origin": item.get("conditional") is True
            and item.get("origin_unresolved") is True,
            "no_false_conditional_branch_elsewhere": not other_supported,
        },
    }


def frozen_mate_mask_audit(index, truth, output):
    from scripts import fragment_retrieval_cloud as engine

    if not Path(engine.__file__).with_name("fragment_retrieval_mate_masks.py").exists():
        return None
    from scripts.fragment_retrieval_mate_masks import lookup_group_masks

    seed = index.get(output["seed"])
    groups, masks = lookup_group_masks(index, (seed.r1, seed.r2))
    result = dict(zip(groups, masks, strict=True))
    expected = {
        r["group"]: int(r["raw_38_seed_arm_hits"][0]) + 2 * int(r["raw_38_seed_arm_hits"][1])
        for r in truth
        if any(r["raw_38_seed_arm_hits"])
    }
    return {
        "groups": len(result),
        "groups_by_mask": dict(Counter(result.values())),
        "match_all_orientations_and_mates": expected == result,
    }


def native_mask_scope_costs(index, output):
    """Replay the native early-stop scan to count raw word probes excluded from Python work counters."""
    r = output["retrieval"]
    if "first_mate_masks" not in r:
        return None
    paths = output["paths"]
    seqs = (
        r["first_query"]["sequences"],
        [paths[n]["sequence"] for n in r["second_query"]["source_path_ids"]],
    )
    costs = {}
    for label, source in zip(("first", "second"), seqs, strict=True):
        words = {
            raw[i : i + 38]
            for s in source
            for raw in (s, reverse_complement(s))
            for i in range(len(raw) - 37)
        }
        gids = r[label + "_group_ids"]
        masks = r[label + "_mate_masks"]
        probes = 0
        for g, expected in zip(gids, masks, strict=True):
            actual = 0
            for i, raw in enumerate(index.group_sequences(g)):
                for pos in range(len(raw) - 37):
                    probes += 1
                    if raw[pos : pos + 38] in words:
                        actual |= 1 << i
                        break
            if actual != expected:
                raise ValueError("Second-scope native result differs from paired raw words")
        costs[label] = {
            "groups": len(gids),
            "mate_decodes": 2 * len(gids),
            "raw_38mer_membership_probes": probes,
            "source_word_windows_examined": sum(2 * (len(s) - 37) for s in source),
            "distinct_source_words": len(words),
        }
    return costs


def score_cloud(index, truth, output, site=54):
    by_id = {r["group"]: r for r in truth}
    emitted = {g["group_id"]: g for g in output.get("groups", ())}
    first = set(output.get("retrieval", {}).get("first_group_ids", ()))
    expected_first = {g for g, r in by_id.items() if any(r["raw_38_seed_arm_hits"])}
    count = Counter()
    missing = []
    ownership = True
    index_identity = True
    wrong_poses = []
    for n, r in by_id.items():
        item = emitted.get(n, {})
        expected = {tuple(z) for z in r["reference_layouts"]}
        candidate = layouts(item, "candidate_layouts", "paired")
        registered = layouts(item, "registered_layouts", "paired")
        count["physical_pairs"] += r["copies"]
        count["literal_expected_layouts"] += len(expected)
        count["candidate_layouts"] += len(candidate)
        count["registered_layouts"] += len(registered)
        count["true_candidate_layouts"] += len(candidate & expected)
        count["true_registered_layouts"] += len(registered & expected)
        count["conditional_spurious_candidate_poses"] += len(candidate - expected)
        count["spurious_registered_layouts"] += len(registered - expected)
        count["expected_missing_from_candidates"] += len(expected - candidate)
        count["expected_missing_from_registration"] += len(expected - registered)
        if expected - candidate:
            missing.append(n)
        if registered - expected:
            wrong_poses.append([n, sorted(registered - expected)])
        if r["origin"] == "foreign":
            count["foreign_one_arm_groups"] += 1
            count["foreign_retrieved_groups"] += n in first
            count["foreign_paired_candidate_groups"] += bool(candidate)
            count["foreign_conditionally_registered_groups"] += bool(registered)
        if n not in emitted or item.get("physical_count") != r["copies"]:
            ownership = False
        seq = index.group_sequences(n)
        owners = sha256()
        for ident in index.group_ids(n):
            owners.update((ident + "\n").encode())
        if (
            owners.hexdigest() != r["owner_stream_sha256"]
            or sha256("".join(seq).encode()).hexdigest() != r["key"]
        ):
            index_identity = False
    remote = {r["group"] for r in truth if r["origin"] == "foreign"}
    deferred = {r["group_id"] for r in output.get("retrieval", {}).get("remote_tail_query_recipes", ())}
    rare = audit_sparse(index, truth, output, site)
    return {
        "counts": dict(count),
        "reported_group_statuses": dict(Counter(g["status"] for g in emitted.values())),
        "native_first_ring_mask_audit": frozen_mate_mask_audit(index, truth, output),
        "native_per_mate_literally_replayed_costs": native_mask_scope_costs(index, output),
        "first_ring_expected": len(expected_first),
        "first_ring_reported": len(first),
        "first_and_second_unique_paths_total": len(output.get("paths", ())),
        "second_ring_reported": len(output.get("retrieval", {}).get("second_group_ids", ())),
        "remote_query_recipes": len(deferred),
        "groups_awaiting_registration": len(output.get("unresolved_group_ids", ())),
        "nonempty_projected_trajectory_sites": len(output.get("trajectory_atoms", ())),
        "raw_joint_checks": output.get("work", {}).get("joint_raw_overlap_checks", 0),
        "missing_candidate_group_ids": missing,
        "wrong_registered_poses": wrong_poses,
        "allele": rare,
        "checks": {
            "complete_seed_38_first_ring": expected_first == first,
            "remote_unresolved_query_preserved": remote
            <= (deferred | set(output.get("unresolved_group_ids", ()))),
            "local_registrations_conditional_on_origin": all(
                g.get("origin_unresolved") is True for g in emitted.values()
            ),
            "literal_local_placements_all_candidates": count["expected_missing_from_candidates"] == 0,
            "literal_local_placements_all_conditionally_registered": count[
                "expected_missing_from_registration"
            ]
            == 0,
            "no_incorrect_registered_placement": not wrong_poses,
            "every_retrieved_ID_reopens_expected_catalog": expected_first == first and index_identity,
            "all_expected_groups_have_expanded_physical_records": ownership and index_identity,
            "foreign_never_conditionally_registered": count["foreign_conditionally_registered_groups"]
            == 0,
            **rare["checks"],
        },
    }


def score_repeat(ix, truth, output, case):
    if case == "visible-repeat":
        raw = truth["groups"][-1]
        n, expected, owners = raw["group"], {tuple(p) for p in raw["poses"]}, raw["owners"]
    else:
        owners = truth["duplicate_ids"]
        n = ix.group_for_id(owners[0])
        expected = {(-115, -100, False), (185, 200, False)}
    groups = {g["group_id"]: g for g in output.get("groups", ())}
    row = groups.get(n, {})
    candidates = layouts(row, "candidate_layouts", "paired")
    registered = layouts(row, "registered_layouts", "paired")
    return {
        "physical_owners": owners,
        "expected_poses": sorted(expected),
        "candidate_poses": sorted(candidates),
        "registered_poses": sorted(registered),
        "expected_cartesian_assignments": len(expected) ** len(owners),
        "extra_conditional_poses": sorted(candidates - expected),
        "candidates_before_plant_truth_cartesian": len(candidates) ** len(owners),
        "joint_combinations_solved": False,
        "compatible_assignments_implied_by_candidate_poses": len(candidates & expected) ** len(owners),
        "group_status": row.get("status"),
        "full_ownership_in_catalog": set(ix.group_ids(n)) == set(owners),
        "search_tail": [
            r["group_id"] for r in output.get("retrieval", {}).get("remote_tail_query_recipes", ())
        ],
        "checks": {
            "physical_owner_count_preserved": row.get("physical_count") == len(owners),
            "all_true_poses_visible_as_candidates": expected <= candidates,
            "strict_unique_not_asserted_for_repeat": not registered
            and row.get("origin_unresolved") is True,
        },
    }


def flank_grade(ix, truth, data, site):
    raw = bilateral_truth(ix, truth, site + 56)
    call = next((c for c in data["allele_support"] if (c["frame"], c["site"]) == ("paired", site)), {})
    tier = call.get("flank_evidence", {})
    true_groups = {r["group"]: r for r in truth}
    members = {r["id"]: r for r in tier.get("members", ())}
    seedgroup = ix.group_for_id(data["seed"])
    gid = lambda m: seedgroup if m["group_id"] is None else m["group_id"]
    ownermaps = {}
    membership_ok = True
    for m in members.values():
        n = gid(m)
        if n not in ownermaps:
            ownermaps[n] = set(ix.group_ids(n))
        expected = true_groups[n]
        membership_ok &= (
            expected["origin"] == m["base"]
            and [*m["starts"], m["flipped"]] in expected["reference_layouts"]
        )
        for cid in m["quality_class_ids"]:
            cls = data["quality_classes"][cid]
            if "physical_ids" in cls:
                actual = set(cls["physical_ids"])
            else:
                actual = ownermaps[n] - set(cls.get("excluded_ids", ()))
            membership_ok &= (
                cid == cls["quality_class_id"]
                and cls.get("group_id", n) == n
                and actual <= ownermaps[n]
                and cls["physical_count"] == len(actual)
                and cls["q1"] == cls["q2"] == "D" * 150
            )
    checked = set()
    anchors_ok = True
    for p in tier.get("pairs", ()):
        a, b = [members[i] for i in p["members"]]
        x, y = gid(a), gid(b)
        if a["base"] != "A" or b["base"] != "G" or a["starts"] == b["starts"]:
            anchors_ok = False
        checked.add((x, y))
        for side, h in enumerate(p["anchors"]):
            start, end = h["start"], h["end"]
            seqs = []
            for m, n, idx in zip((a, b), (x, y), h["mates"], strict=True):
                r1, r2 = ix.group_sequences(n)
                seq = (r1, reverse_complement(r2))[idx]
                pos = start - m["starts"][idx]
                seqs.append(seq[pos : pos + 38] if pos >= 0 else "")
            anchors_ok &= (
                end - start == len(seqs[0]) == 38
                and seqs[0] == seqs[1]
                and (start > site if side else end <= site)
            )
    pair_hash = sha256(json.dumps(sorted(checked)).encode()).hexdigest()
    supported = sorted([sorted(pair) for pair in tier.get("supported_allele_pairs", ())])
    other = [
        (r["frame"], r["site"], r["flank_evidence"]["supported_allele_pairs"])
        for r in data["allele_support"]
        if (r["frame"], r["site"]) != ("paired", site)
        and r.get("flank_evidence", {}).get("supported_allele_pairs")
    ]
    return {
        "oracle_bilateral_group_pairs": raw["n_bilateral_group_pairs"],
        "reported_member_pairs": len(tier.get("pairs", ())),
        "reported_distinct_group_pairs": len(checked),
        "eligible_allele_groups": {a: len(v) for a, v in raw["eligible_allele_groups"].items()},
        "bilateral_independent_starts": raw["independent_starts"],
        "supported": supported,
        "tier_status": tier.get("status"),
        "other_called_sites": other,
        "checks": {
            "ordinary_alleles_recovered": call.get("conditional_alleles") == ["A", "G"],
            "cross_witness_truth_agrees": supported == ([["A", "G"]] if raw["qualifies"] else []),
            "every_exact_anchor_and_raw_source_matches": anchors_ok and membership_ok,
            "all_and_only_eligible_group_pairs": pair_hash == raw["paired_group_ids_sha256"],
            "kept_source_uncertainty": tier.get("origin_unresolved") is True,
            "no_other_strong_sites": not other,
        },
    }


def qualify(root, run_id, *, flanks=False, partition=False):
    from scripts.fragment_retrieval_cloud import run_cloud
    from scripts.fragment_whole_runstate import pack, unpack

    bound = read_json(root / "materials" / "bound.json")
    if bound["protocol"] != PROTOCOL or digest(root / "protocol.md") != PROTOCOL:
        raise ValueError("Unregistered material")
    sources = source_binding()
    dest = root / run_id
    dest.mkdir()
    reports = {}
    cases = (
        *CASES,
        "visible-repeat",
        "historic-repeat",
        "remote-twin",
        *(FLANK_CASES if flanks else ()),
    )
    if flanks:
        from scripts.fragment_retrieval_flank_evidence import annotate_flanks

        if digest(root / "paired-flanks" / "protocol.md") != FLANK_PROTOCOL:
            raise ValueError("Changed independent flank protocol")
    for case in cases:
        if case in FLANK_CASES:
            folder = root / "paired-flanks" / "materials" / case
            meta = read_json(folder / "material.json")
            bound_flank = read_json(folder.parent / "bound.json")[case]
            if (
                digest(folder / "material.json") != bound_flank["material"]
                or digest(folder / "bilateral-truth.json") != bound_flank["bilateral_truth"]
                or digest(folder / "oracle.json") != meta["oracle_sha256"]
            ):
                raise ValueError("Flank materials changed")
            seed, cfg = meta["seed"], GEOMETRY
            expected_manifest = meta["index_manifest_sha256"]
        elif case == "remote-twin":
            folder = root / case / "materials"
            truth = read_json(folder / "truth.json")
            seed, cfg = truth["seed"], GEOMETRY
            expected_manifest = truth["index_manifest_sha256"]
        elif case == "visible-repeat":
            folder = root / case / "materials"
            truth = read_json(folder / "truth.json")
            seed = truth["seed"]
            cfg = visible_repeat_panel()[1]
            expected_manifest = truth["manifest_sha256"]
        elif case == "historic-repeat":
            folder = REPEAT
            truth = read_json(folder / "acceptance-final.json")
            expected_manifest = bound["repeat_index"]
            if digest(folder / "acceptance-final.json") != bound["repeated_truth"]:
                raise ValueError("Historical repeated truth changed")
            seed, cfg = "seed", GEOMETRY
        else:
            folder = root / "materials" / case
            meta = read_json(folder / "material.json")
            if (
                digest(folder / "material.json") != bound["material_receipts"][case]
                or digest(folder / "oracle.json") != meta["oracle_sha256"]
            ):
                raise ValueError("Raw material drift")
            expected_manifest = meta["index_manifest_sha256"]
            seed, cfg = meta["seed"], GEOMETRY
        if digest(folder / "index-v2" / "manifest.json") != expected_manifest:
            raise ValueError("Index drift")
        with WholeIndex(folder / "index-v2") as ix:
            start = perf_counter()
            out = (
                run_cloud(ix, seed, cfg, mate_partition=True) if partition else run_cloud(ix, seed, cfg)
            )
            if flanks and "flank_work" not in out:
                out = annotate_flanks(out, max_pair_checks=cfg.budget)
            dt = perf_counter() - start
            target = dest / (case + ".json.gz")
            pack(target, out)
            output = unpack(target)
            if case in (*CASES, *FLANK_CASES):
                site = 230 if case in FLANK_CASES else 54
                truth_rows = read_json(folder / "oracle.json")
                report = score_cloud(ix, truth_rows, output, site)
                if flanks:
                    report["flank_grade"] = flank_grade(ix, truth_rows, output, site)
            elif case == "remote-twin":
                report = score_cloud(ix, truth["sequence_feasible"], output)
                if flanks:
                    report["flank_grade"] = flank_grade(ix, truth["sequence_feasible"], output, 54)
                report["known_origin_limit"] = {
                    k: truth[k]
                    for k in (
                        "true_local_G_owners",
                        "all_G_compatible_owners",
                        "G_independent_start_pairs",
                        "locally_generated_id",
                        "distally_generated_id",
                    )
                }
            else:
                report = score_repeat(ix, truth, output, case)
                if flanks:
                    strong = [
                        (r["frame"], r["site"], r["flank_evidence"]["supported_allele_pairs"])
                        for r in output.get("allele_support", ())
                        if r.get("flank_evidence", {}).get("supported_allele_pairs")
                    ]
                    report["repeat_spurious_bilateral_calls"] = strong
                    report["checks"]["repeat_alternatives_never_strong_votes"] = not strong
            report.update(
                elapsed_seconds=dt,
                output_sha256=digest(target),
                index_manifest_sha256=expected_manifest,
                seed=seed,
                status=output["status"],
                reason=output.get("reason"),
                stopped_at=output.get("resource_stage"),
                work=output.get("work", {}),
                flank_work=output.get("flank_work"),
            )
            reports[case] = report
            save(dest / (case + "-receipt.json"), report)
            print(case, report.get("checks"), round(dt, 4), flush=True)
    if sources != source_binding():
        raise RuntimeError("Implementation changed during evaluation")
    checks = all(
        r["status"] == "bounded_complete"
        and all(r["checks"].values())
        and all(r.get("flank_grade", {}).get("checks", {}).values())
        and (
            not r.get("native_first_ring_mask_audit")
            or r["native_first_ring_mask_audit"]["match_all_orientations_and_mates"]
        )
        for r in reports.values()
    )
    save(
        dest / "summary.json",
        {
            "frozen_protocol": PROTOCOL,
            "sources": sources,
            "cases": reports,
            "mate_partition": partition,
            "bilateral_flanks": flanks,
            "all_independent_checks": checks,
        },
    )
    if not checks:
        raise SystemExit(1)


def semantic_hashes(output):
    """Compare observable layouts and source/Q evidence after re-addressing path IDs by exact sequence."""
    from scripts.fragment_whole_runstate import fingerprint

    seqs = [sha256(p["sequence"].encode()).hexdigest() for p in output["paths"]]

    def mapped(row):
        if isinstance(row, list):
            return [mapped(v) for v in row]
        if not isinstance(row, dict):
            return row
        ans = {}
        for k, v in row.items():
            if k == "path_id":
                ans[k] = seqs[v]
            elif k == "path_ids":
                ans[k] = [seqs[i] for i in v]
            else:
                ans[k] = mapped(v)
        return ans

    def sorted_maps(items):
        return sorted(map(fingerprint, map(mapped, items)))

    def atoms(name):
        out = []
        for r in output[name]:
            obs = {k: v for k, v in r.items() if k != "path_ids"}
            obs["path_ids"] = sorted(seqs[i] for i in r["path_ids"])
            out.append(fingerprint(obs))
        return sorted(out)

    groupfields = (
        "candidate_layouts",
        "registered_layouts",
        "partial_candidates",
        "outside_scope_candidates",
    )
    groups = {
        g["group_id"]: {
            "status": g["status"],
            "origin_unresolved": g["origin_unresolved"],
            "n": g["physical_count"],
            **{k: sorted_maps(g[k]) for k in groupfields},
        }
        for g in output["groups"]
    }
    visible = sorted(
        (seqs[p["path_id"]], sorted_maps(p["placements"])) for p in output["paths"] if p["placements"]
    )
    science = {
        "base_coordinates": atoms("trajectory_atoms"),
        "directed_steps": atoms("observed_steps"),
        "allele_and_flank_owners": sorted_maps(output["allele_support"]),
        "quality_source_handles": output["quality_classes"],
        "layouts_by_physical_group": groups,
        "all_nonempty_oriented_path_placements": visible,
        "seed_skeleton": mapped(output["skeleton"]),
        "frames": output["frames"],
        "first_group_ids": output["retrieval"]["first_group_ids"],
        "second_group_ids": output["retrieval"]["second_group_ids"],
        "residual_remote_queries": sorted_maps(output["retrieval"]["remote_tail_query_recipes"]),
        "first_paired_sources": sorted_maps(output["first_scope_paired_registrations"]),
    }
    return {k: fingerprint(v) for k, v in science.items()}


def compare_partition(root, off, on, name):
    from scripts.fragment_whole_runstate import unpack

    summaries = [read_json(root / run / "summary.json") for run in (off, on)]
    if summaries[0]["sources"] != summaries[1]["sources"]:
        raise ValueError("Partition comparison requires the same frozen source and scorer")
    if set(summaries[0]["cases"]) != set(summaries[1]["cases"]):
        raise ValueError("Partition case sets differ")
    out = {}
    for case in summaries[0]["cases"]:
        records = [s["cases"][case] for s in summaries]
        files = [root / run / (case + ".json.gz") for run in (off, on)]
        for s, f in zip(records, files, strict=True):
            if s["output_sha256"] != digest(f):
                raise ValueError("Prediction changed after seal")
        hashes = [semantic_hashes(unpack(f)) for f in files]
        out[case] = {
            "fields_equal": {k: hashes[0][k] == hashes[1][k] for k in hashes[0]},
            "hashes": hashes,
            "all_equal": hashes[0] == hashes[1],
            "timing_seconds": [s["elapsed_seconds"] for s in records],
            "work": [s["work"] for s in records],
            "flank_work": [s["flank_work"] for s in records],
        }
    save(
        root / name,
        {
            "cases": out,
            "all_science_equal": all(v["all_equal"] for v in out.values()),
            "frozen_sources": summaries[0]["sources"],
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action",
        choices=(
            "materials",
            "repeat-material",
            "twin-material",
            "flank-material",
            "legacy",
            "qualify",
            "compare",
        ),
    )
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--run-id", default="qualification-v1")
    parser.add_argument("--cutadapt")
    parser.add_argument("--flanks", action="store_true")
    parser.add_argument("--partition", action="store_true")
    parser.add_argument("--off")
    parser.add_argument("--on")
    args = parser.parse_args()
    if args.action == "materials":
        materials(args.output, args.cutadapt)
    elif args.action == "repeat-material":
        visible_repeat_materials(args.output, args.cutadapt)
    elif args.action == "twin-material":
        twin_material(args.output, args.cutadapt)
    elif args.action == "flank-material":
        flank_material(args.output, args.cutadapt)
    elif args.action == "compare":
        if not args.off or not args.on:
            parser.error("--off and --on must name two frozen runs")
        compare_partition(args.output, args.off, args.on, args.run_id)
    elif args.action == "legacy":
        legacy(args.output, args.run_id)
    else:
        qualify(args.output, args.run_id, flanks=args.flanks, partition=args.partition)


if __name__ == "__main__":
    main()
