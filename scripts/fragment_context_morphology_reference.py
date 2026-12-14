"""Check completed shape discovery against a reference in a separate process."""

from argparse import ArgumentParser
from itertools import islice
import json
from pathlib import Path

from scripts.fragment_multi_seed import _swap
from scripts.fragment_real_fastq import fastq_pairs, reference_validation


def check_context(context, rows, map_pair):
    root = map_pair(rows[context["seed"]])
    placements = {}
    for group in context["placement_groups"]:
        for name in group["physical_ids"]:
            placements.setdefault(name, set()).add(tuple(group["starts"]))
    correct, discordant, confirmable_starts = set(), set(), set()
    if root is not None:
        for name, proposed in placements.items():
            raw = rows[name]
            truth = {(hit[1] - root[1], hit[2] - root[1])
                     for candidate in (raw, _swap(raw)) if (hit := map_pair(candidate)) and hit[0] == root[0]}
            if len(truth) != 1:
                continue
            if truth & proposed:
                correct.add(name)
                confirmable_starts.update(truth)
            else:
                discordant.add(name)
    return {"seed": context["seed"], "reference_seed_unique": root is not None,
            "correct_ids": sorted(correct), "discordant_ids": sorted(discordant),
            "distinct_correct_starts": len(confirmable_starts)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("r1", type=Path)
    parser.add_argument("r2", type=Path)
    parser.add_argument("--max-pairs", type=int, default=180_000)
    args = parser.parse_args()
    report = json.loads(args.audit.read_text())
    related = [report["baseline"]]
    for c in report["contacts"]:
        related.extend(c[side] for side in ("near", "alternate") if side in c)
    required = {c["seed"] for c in related} | {name for c in related for group in c["placement_groups"]
                                             for name in group["physical_ids"]}
    observations = {}
    for row in islice(fastq_pairs(args.r1, args.r2), args.max_pairs):
        if row.pair_id in required:
            observations[row.pair_id] = row
            if observations.keys() == required:
                break
    if observations.keys() != required:
        parser.error("some reported physical IDs are absent from the frozen prefix")
    map_pair, _, _ = reference_validation(args.reference, ())
    checked = [check_context(context, observations, map_pair) for context in related]
    source = checked[0]
    near, offscope = set(source["correct_ids"]), set(source["discordant_ids"])
    contacts = []
    for item in report["contacts"]:
        names = {layout["molecule"] for layout in item["continuation"]}
        contacts.append({"paired_starts": item["paired_starts"], "reference_local_ids": sorted(names & near),
                         "reference_discordant_ids": sorted(names & offscope)})
    print(json.dumps({"audit": args.audit.name, "contexts": checked, "contacts": contacts}, indent=2))


if __name__ == "__main__":
    main()
