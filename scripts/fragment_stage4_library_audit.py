"""Check two separately frozen panels from one independent library, retaining both verdicts."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

from scripts.fragment_real_fastq import fastq_pairs
from scripts.fragment_stage3_acceptance import read_json, sha, write_json


def checked_ledger(path):
    entries = {}
    for line in path.read_text().splitlines():
        digest, raw = line.split(maxsplit=1)
        file = Path(raw)
        if file in entries or sha(file) != digest:
            raise ValueError(f"changed or duplicate sealed file {file}")
        entries[file] = digest
    return entries


def inspect_library(roots):
    panels = {}
    windows = Counter()
    pairs = Counter()
    owners = Counter()
    intervals = []
    replays = []
    distant = []
    errors = []
    common_source = None
    reference = None
    for root in roots:
        blind = root / "blind"
        source = checked_ledger(blind / "source-inputs.sha256")
        code = {p:d for p,d in source.items() if p.suffix == ".py" and not p.is_absolute()}
        if not code or (common_source is not None and any(code.get(p) != h for p,h in common_source.items())):
            raise ValueError("frozen inference source differs across panels")
        if common_source is None:
            common_source = code
        checked_ledger(blind / "seed-inputs.sha256")
        sealed = checked_ledger(blind / "sealed-predictions.sha256")
        summary = read_json(blind / "summary.json")
        panels[root.name] = dict(passed=summary["passed"], gates=summary["gates"],
                                 sha256=sha(blind / "summary.json"), ordinary_seeds=summary["seeds"])
        for block in range(3):
            folder = blind / str(block)
            material = read_json(folder / "freeze.json")
            score = read_json(folder / "score.json")
            if score["discovery_sha256"] != sealed[folder / "discovery.json"]:
                raise ValueError("scored discovery differs from sealed result")
            if reference and reference != score["panel_sha256"]:
                raise ValueError("different independent reference panels")
            reference = score["panel_sha256"]
            run = material["run"]
            raw = [folder / f"{run}_{mate}.fastq.gz" for mate in (1,2)]
            for path in (*raw, *map(Path,material["files"])):
                frozen = material["raw_sha256"] if path in raw else material["file_sha256"]
                if sha(path) != frozen[str(path)]:
                    raise ValueError(f"changed input {path}")
            first, last = material["first"], material["last"]
            ordinal = first - 1
            for ordinal,row in enumerate(fastq_pairs(*raw), first):
                if row.pair_id != f"{run}.{ordinal}":
                    raise ValueError(f"physical read ID differs from ordinal at {ordinal}")
            if ordinal != last:
                raise ValueError("incomplete raw interval")
            intervals.append((run,first,last))
            for item in score["results"]:
                pairs[item["status"]] += 1
                owners.update(item.get("joint_owner_score",{}).values())
                if item["status"] == "wrong" or "wrong" in item.get("joint_owner_score",{}).values():
                    errors.append(item["seeds"])
                if (item["kind"] != "cyclic_control" and item["status"] == "distant_unjoined" and
                        item["local_status"] == ["bounded_complete"]*2 and not item["frames"]):
                    distant.append(dict(panel=root.name,block=block,seeds=item["seeds"],
                                        kind=item["kind"],reference=item["reference"]))
            for stem in ("","target-"):
                path = folder / (stem+"ablation.json")
                record = read_json(path)
                if record["status"] != "contraction_replayed":
                    continue
                audit = read_json(folder / (stem+"raw-phase-audit.json"))
                if (audit["ablation_sha"] != sealed[path] or audit["status"] != "raw_witnesses_verified" or
                        audit["unremoved_reference_bridge_ids"] or audit["removed_without_reference_bridge"] or
                        not audit["marginals_still_supported"] or not audit["reference_agrees"]):
                    raise ValueError("replay lacks a complete independent bridge audit")
                hidden, restored = record["hidden_phase"], record["restored_phase"]
                if not (hidden and restored and record["hidden_frames"] == record["restored_frames"]
                        and all(p["remaining"]==2 and not p["bridge_ids"] for p in hidden)
                        and all(p["remaining"]==1 and set(p["bridge_ids"])==set(record["removed"]) for p in restored)):
                    raise ValueError("raw replay failed to separate placement and phase")
                replays.append(dict(panel=root.name,block=block,source=path.name,seeds=record["seeds"],
                                    sites=record["sites"],witnesses=audit["independently_placed_bridges"]))
        windows.update(summary["local_status"])
    intervals.sort()
    if len({run for run,_,_ in intervals}) != 1 or any(a[2]>=b[1] for a,b in zip(intervals,intervals[1:])):
        raise ValueError("panels must use disjoint physical IDs from the same library")
    return dict(library=intervals[0][0],panels=panels,unchanged_code_files=len(common_source),
                reference_panel_sha=reference,raw_intervals=intervals,
                verified_physical_ids=sum(last-first+1 for _,first,last in intervals),
                reference_grades=dict(pairs),ordinary_window_status=dict(windows),
                scoreable_pairs=sum(pairs.values())-pairs["reference_unresolved"],
                promoted_owner_observations=dict(owners),known_errors=errors,natural_distant=distant,
                independently_replayed=replays,single_panel_all_gates=any(p["passed"] for p in panels.values()),
                library_mechanism_gates=dict(correct_join=bool(pairs["correct"]),zero_known_wrong=not errors,
                                             natural_distant_challenge=bool(distant),raw_phase_replay=bool(replays)))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("panels",type=Path,nargs=2)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    write_json(args.output,inspect_library(args.panels))
