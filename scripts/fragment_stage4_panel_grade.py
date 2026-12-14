"""Grade a single preregistered Stage 4 panel from sealed artifacts only.

This reader never maps raw reads or runs inference. It verifies the frozen
panel and all prediction hashes before consulting reference scores/audits.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path
import re


def _read(path):
    return json.loads(path.read_text())


def _sha(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def _ledger(path, expected):
    entries = {}
    for line in path.read_text().splitlines():
        _check(bool(line.strip()), f"blank ledger row: {path}")
        parts = line.split(maxsplit=1)
        _check(len(parts) == 2 and re.fullmatch(r"[0-9a-f]{64}", parts[0]), f"invalid ledger row: {path}")
        digest, raw = parts
        candidate = Path(raw)
        # Existing ledgers use absolute paths; allow portable paths relative to
        # their own ledger as well. Never resolve against an arbitrary CWD.
        candidate = (candidate if candidate.is_absolute() else path.parent / candidate).resolve()
        _check(candidate not in entries, f"duplicate sealed path: {candidate}")
        _check(candidate.is_file() and _sha(candidate) == digest, f"changed sealed file: {candidate}")
        entries[candidate] = digest
    _check(set(entries) == {p.resolve() for p in expected}, f"incomplete or unexpected sealed manifest: {path}")
    return entries


def _remaining(phase):
    options = phase.get("options", ())
    return [o.get("paths", ()) for o in options if not o.get("contradicted_by")]


def _starts_supported(phase):
    alleles = phase.get("alleles", ())
    marginals = phase.get("marginal_starts_without_bridges", ())
    if len(alleles) != 2 or len(marginals) != 2:
        return False
    try:
        return all(len(bases) == 2 and len(set(bases)) == 2 and
                   all(len({tuple(s) for s in marginals[i].get(b, ())}) >= 2 for b in bases)
                   for i, bases in enumerate(alleles))
    except TypeError:
        return False


def _valid_options(phase):
    alleles = phase.get("alleles", ())
    options = phase.get("options", ())
    if len(alleles) != 2 or any(len(a) != 2 or len(set(a)) != 2 for a in alleles) or len(options) != 2:
        return False
    encodings = []
    for option in options:
        paths = option.get("paths", ())
        if len(paths) != 2 or any(len(path) != 2 for path in paths):
            return False
        if any({path[i] for path in paths} != set(alleles[i]) for i in (0, 1)):
            return False
        encodings.append(tuple(sorted(tuple(path) for path in paths)))
    return len(set(encodings)) == 2


def _phase_proof(ab, audit, scored):
    """Recompute proof conditions rather than trusting a successful status tag."""
    reasons = []
    def require(condition, reason):
        if not condition:
            reasons.append(reason)
    require(ab.get("status") == "contraction_replayed", "no_replayed_contraction")
    if ab.get("status") != "contraction_replayed":
        return reasons
    seeds, sites, removed = ab.get("seeds", ()), ab.get("sites", ()), ab.get("removed", ())
    require(len(seeds) == 2 and len(set(seeds)) == 2, "invalid_replay_seeds")
    require(len(sites) == 2 and len(set(sites)) == 2, "invalid_replay_sites")
    require(bool(removed) and len(set(removed)) == len(removed) and not set(removed).intersection(seeds), "invalid_physical_removal")
    hidden, restored = ab.get("hidden_phase", ()), ab.get("restored_phase", ())
    require(bool(ab.get("hidden_frames")) and ab.get("hidden_frames") == ab.get("restored_frames"), "placement_changed_or_unresolved")
    require(bool(hidden) and bool(restored), "missing_phase_replay")
    for ph in hidden:
        require(ph.get("sites") == list(sites) and ph.get("remaining") == 2 and
                len(ph.get("options", ())) == 2 and len(_remaining(ph)) == 2 and
                not ph.get("bridge_ids") and ph.get("marginals_remain_independent") is True and
                _starts_supported(ph) and _valid_options(ph), "hidden_phase_or_single_site_starts_invalid")
    for ph in restored:
        require(ph.get("sites") == list(sites) and ph.get("remaining") == 1 and
                len(ph.get("options", ())) == 2 and len(_remaining(ph)) == 1 and
                set(ph.get("bridge_ids", ())) == set(removed) and
                ph.get("marginals_remain_independent") is True and _starts_supported(ph) and _valid_options(ph),
                "restored_phase_or_single_site_starts_invalid")
    if audit is None:
        reasons.append("missing_raw_audit")
        return reasons
    require(audit.get("status") == "raw_witnesses_verified", "raw_audit_not_verified")
    require(audit.get("seeds") == list(seeds) and audit.get("sites") == list(sites), "raw_audit_case_mismatch")
    require(audit.get("reference_agrees") is True and audit.get("marginals_still_supported") is True,
            "raw_reference_or_marginals_failed")
    require(audit.get("unremoved_reference_bridge_ids") == [] and
            audit.get("removed_without_reference_bridge") == [], "incomplete_or_unrelated_removal")
    links = audit.get("independently_placed_bridges", {})
    require(bool(links) and set(links) == set(removed), "raw_witness_set_mismatch")
    counts = audit.get("remaining_start_counts", ())
    alleles = restored[0].get("alleles", ()) if restored else ()
    require(len(counts) == 2 and len(alleles) == 2 and all(
        type(counts[i].get(b)) is int and counts[i][b] >= 2
        for i, bases in enumerate(alleles) for b in bases), "reference_single_site_starts_invalid")
    for ph in restored:
        require(all(h.get("alleles") == ph.get("alleles") for h in hidden), "replay_alleles_changed")
        require(all(set(o.get("contradicted_by", ())) ==
                    {name for name, bases in links.items() if list(bases) not in o.get("paths", ())}
                    for o in ph.get("options", ())), "restoration_exclusions_not_explained_by_raw_witnesses")
        surviving = _remaining(ph)
        require(len(surviving) == 1 and bool(links) and
                all(list(bases) in surviving[0] for bases in links.values()), "reference_calls_disagree_with_restoration")
    witnesses = []
    for result in scored:
        if result.get("seeds") != list(seeds) or result.get("status") not in {"correct", "truth_retained"}:
            continue
        for ph in result.get("phases", ()):
            calls = ph.get("reference_confirmed_alleles", {})
            if ph.get("sites") == list(sites) and ph.get("remaining") == 1:
                witnesses.extend(n for n, bases in calls.items() if n in links and list(bases) == list(links[n]))
    require(bool(witnesses), "missing_scored_reference_allele_witness")
    return sorted(set(reasons))


def grade_panel(root: Path):
    root = Path(root).resolve()
    blind = root / "blind"
    plan_path = root / "input" / "panel-plan.json"
    plan = _read(plan_path)
    blocks = plan.get("blocks", ())
    _check(bool(blocks) and all(type(b) is int and b >= 0 for b in blocks) and len(set(blocks)) == len(blocks), "invalid frozen blocks")
    maximum = plan.get("max_extra_replays", 0)
    _check(type(maximum) is int and maximum >= 0, "invalid extra replay limit")
    actual = {p.name for p in blind.iterdir() if p.is_dir() and p.name.isdecimal()}
    _check(actual == {str(b) for b in blocks}, "panel blocks differ from preregistration")
    seed_paths, predictions, replay_files = [], [], {}
    for block in blocks:
        folder = blind / str(block)
        seed_paths.extend(folder / name for name in ("freeze.json", "phase-screen.json"))
        predictions.extend(folder / name for name in ("discovery.json", "ablation.json", "target-ablation.json"))
        extra = sorted(folder.glob("replay-*.json"))
        _check(len(extra) <= maximum and {p.name for p in extra} == {f"replay-{i}.json" for i in range(len(extra))}, "extra replay indices are not contiguous or exceed frozen cap")
        predictions.extend(extra)
        replay_files[block] = [(folder / "ablation.json", folder / "raw-phase-audit.json"),
            (folder / "target-ablation.json", folder / "target-raw-phase-audit.json"),
            *((p, folder / f"audit-{int(p.stem.split('-')[1])}.json") for p in sorted(extra, key=lambda p: int(p.stem.split('-')[1])))]
        _check(not {p.name for p in folder.glob("audit-*.json")} - {a.name for _, a in replay_files[block]}, "audit without frozen replay")
    seed_ledger = _ledger(blind / "seed-inputs.sha256", seed_paths)
    sealed = _ledger(blind / "sealed-predictions.sha256", predictions)
    scores, replay_rows, primary, windows, strata = [], [], [], Counter(), Counter()
    source_hashes = {str(p): h for p, h in seed_ledger.items()} | {str(p): h for p, h in sealed.items()}
    source_hashes[str(plan_path)] = _sha(plan_path)
    reference_panel = None
    per_block = []
    for block in blocks:
        folder = blind / str(block)
        frozen, discovery, score = (_read(folder / f"{name}.json") for name in ("freeze", "discovery", "score"))
        screen = _read(folder / "phase-screen.json")
        _check(discovery.get("freeze_sha") == seed_ledger[(folder / "freeze.json").resolve()] and
               screen.get("freeze_sha") == discovery["freeze_sha"] and
               discovery.get("screen_sha") == seed_ledger[(folder / "phase-screen.json").resolve()], "discovery or nomination input hash mismatch")
        _check(score.get("discovery_sha256") == sealed[(folder / "discovery.json").resolve()], "reference score discovery hash mismatch")
        _check(bool(score.get("panel_sha256")) and (reference_panel is None or reference_panel == score["panel_sha256"]), "reference panels differ")
        reference_panel = score["panel_sha256"]
        names = [x["seed"] for x in frozen["seeds"]]
        _check(len(set(names)) == len(names) and len(names) == discovery.get("seed_count") == score.get("primary_seeds"), "primary denominator mismatch")
        _check(set(discovery.get("nominations", {})) == set(names) and set(names) <= discovery["windows"].keys(), "missing ordinary seed or nomination")
        _check([x["seeds"] for x in screen.get("selected", ())] == discovery.get("enriched_pairs"), "frozen enriched panel changed")
        for item in frozen["seeds"]:
            name = item["seed"]
            status = discovery["windows"][name]["status"]
            windows[status] += 1
            strata[item.get("stratum", "unspecified")] += 1
            primary.append(dict(block=block, seed=name, status=status))
        expected_joins = [(list((n, m)), label) for n in names
            for label, m in sorted(discovery["nominations"][n].items())]
        expected_joins.extend((pair, "phase_screen") for pair in discovery["enriched_pairs"])
        _check([(j.get("seeds"), j.get("kind")) for j in discovery["joins"]] == expected_joins,
               "nominated pair missing from sealed discovery denominator")
        results, joins = score.get("results", ()), discovery["joins"]
        _check(len(results) == len(joins), "scored pair denominator mismatch")
        for result, join in zip(results, joins):
            _check(all(result.get(k) == join.get(k) for k in ("seeds", "kind", "frames", "local_status")), "score prediction fields differ from sealed join")
            _check(len(result["seeds"]) == 2 and all(n in discovery["windows"] for n in result["seeds"]), "pair outside frozen windows")
            _check(result["local_status"] == [discovery["windows"][n]["status"] for n in result["seeds"]], "join window completion mismatch")
            agreement = result.get("seed_insert_agreement", ())
            _check(not agreement or (len(agreement) == 2 and all(type(v) is bool for v in agreement)),
                   "invalid seed insert scoring flags")
            status = result.get("status")
            _check(status in {"correct", "truth_retained", "wrong", "distant_unjoined", "near_unresolved", "reference_unresolved"}, "unknown reference status")
            if status != "reference_unresolved":
                truth, frames = result.get("reference"), result["frames"]
                distant = truth is None or abs(truth[0]) > 1100
                expected = (("correct" if len(frames) == 1 else "truth_retained") if truth in frames else "wrong") if frames else ("distant_unjoined" if distant else "near_unresolved")
                _check(status == expected and result.get("distant") == distant, "reference status contradicts prediction/truth")
            calls = [discovery["windows"][n].get("seed_insert") is not None for n in result["seeds"]]
            scores.append(dict(result, block=block, seed_insert_called=calls))
        score_path = folder / "score.json"
        source_hashes[str(score_path)] = _sha(score_path)
        for replay_path, audit_path in replay_files[block]:
            ablation = _read(replay_path)
            audit = _read(audit_path) if audit_path.exists() else None
            if audit is not None:
                source_hashes[str(audit_path)] = _sha(audit_path)
                for key, expected in (("discovery_sha", score["discovery_sha256"]),
                                      ("ablation_sha", sealed[replay_path.resolve()])):
                    if key in audit or audit.get("status") == "raw_witnesses_verified":
                        _check(audit.get(key) == expected, "raw audit hash mismatch")
            reasons = _phase_proof(ablation, audit, results)
            replay_rows.append(dict(block=block, file=replay_path.name, status=ablation.get("status"),
                verified=not reasons, reasons=reasons, removed=len(ablation.get("removed", ())),
                seeds=ablation.get("seeds"), sites=ablation.get("sites")))
        per_block.append(dict(block=block, primary_seeds=len(names), pairs=len(results), extra_replays=len(replay_files[block]) - 2))
    scoreable = [r for r in scores if r["status"] != "reference_unresolved"]
    insert_checked = [r for r in scoreable if all(r["seed_insert_called"]) and len(r.get("seed_insert_agreement", ())) == 2]
    insert_correct = [r for r in insert_checked if r["seed_insert_agreement"] == [True, True]]
    known_errors = [dict(block=r["block"], seeds=r["seeds"], status=r["status"],
        joint_owner_score=r.get("joint_owner_score", {}), seed_insert_agreement=r.get("seed_insert_agreement"))
        for r in scores if r["status"] == "wrong" or "wrong" in r.get("joint_owner_score", {}).values() or
        (r["status"] != "reference_unresolved" and any(called and not agreement for called, agreement in
            zip(r["seed_insert_called"], r.get("seed_insert_agreement", ()))))]
    challenges = [r for r in scoreable if r["kind"] != "cyclic_control" and
        r["local_status"] == ["bounded_complete"] * 2 and r["status"] in {"distant_unjoined", "truth_retained"}]
    gates = dict(correct_join=any(r["status"] == "correct" and r["local_status"] == ["bounded_complete"] * 2 for r in scoreable),
        no_known_wrong_join=not known_errors,
        natural_repeat_or_distant_challenge=bool(challenges),
        independently_scored_phase_and_ablation=any(r["verified"] for r in replay_rows))
    return dict(passed=all(gates.values()), gates=gates, blocks=blocks, slices=per_block,
        seeds=len(primary), local_status=dict(windows), primary_strata=dict(strata),
        pairs=len(scores), scoreable_pairs=len(scoreable), reference_unresolved_pairs=len(scores)-len(scoreable),
        insert_scoreable_pairs=len(insert_checked), insert_agree_pairs=len(insert_correct),
        insert_unscored_pairs=len(scoreable)-len(insert_checked),
        insert_uncalled_pairs=sum(not all(r["seed_insert_called"]) for r in scoreable),
        insert_seed_observations=sum(sum(r["seed_insert_called"]) for r in scoreable if len(r.get("seed_insert_agreement", ())) == 2),
        insert_uncalled_seed_observations=sum(2 - sum(r["seed_insert_called"]) for r in scoreable),
        reference_grades=dict(Counter(r["status"] for r in scores)),
        by_kind={kind:dict(Counter(r["status"] for r in scores if r["kind"] == kind)) for kind in sorted({r["kind"] for r in scores})},
        joint_owner_grades=dict(Counter(s for r in scores for s in r.get("joint_owner_score", {}).values())),
        natural_challenges=[dict(block=r["block"], seeds=r["seeds"], status=r["status"]) for r in challenges],
        known_errors=known_errors, replay=replay_rows, reference_panel_sha256=reference_panel,
        grader_sha256=_sha(Path(__file__)), source_sha256=source_hashes)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    # Exclusive creation protects historical reports from replacement.
    summary = grade_panel(args.root)
    with args.output.open("x") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
