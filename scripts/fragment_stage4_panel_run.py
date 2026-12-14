"""Run and seal all blocks of a preregistered independent Stage 4 panel."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage4_panel_nominations import screen
from scripts.fragment_stage4_phase_audit import audit
from scripts.fragment_stage4_validation import ablate, discover, phase_cases


def ledger(path, files):
    lines = "".join(f"{sha(file)}  {file}\n" for file in sorted(files))
    if path.exists():
        if path.read_text() != lines:
            raise ValueError(f"changed inputs or outputs: {path}")
    else:
        with path.open("x") as handle:
            handle.write(lines)


def verify(path):
    for line in path.read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if sha(Path(name)) != digest:
            raise ValueError(f"changed frozen file: {name}")


def block(action, root, index):
    folder = root / "blind" / str(index)
    manifest = folder / "freeze.json"
    assay = folder / "phase-screen.json"
    discovery = folder / "discovery.json"
    if action == "screen":
        screen(folder, root.parent)
    elif action == "predict":
        discover(manifest, discovery, phase_screen=assay)
        ablate(manifest, discovery, folder / "ablation.json")
        targets = {k:v["sites"] for k,v in read_json(assay)["nominees"].items()}
        ablate(manifest, discovery, folder / "target-ablation.json", target_sites=targets)
        seen = set()
        for seeds, sites, phase in phase_cases(read_json(discovery)):
            key = (tuple(sorted(phase["bridge_ids"])), sites)
            if key in seen:
                continue
            number = len(seen)
            seen.add(key)
            ablate(manifest, discovery, folder / f"replay-{number}.json", case=(seeds, sites))
            if len(seen) == read_json(root / "input/panel-plan.json")["max_extra_replays"]:
                break
    elif action == "score":
        stage = root.parent / "stage3_benchmarks"
        panel = root / "input/reference.fa"
        subprocess.run([sys.executable,"-m","scripts.fragment_stage4_score",str(stage),str(folder),str(panel)],check=True)
        for entry in (folder / "ablation.json", folder / "target-ablation.json", *sorted(folder.glob("replay-*.json"))):
            name = entry.name.replace("ablation","raw-phase-audit").replace("replay-","audit-")
            write_json(folder / name, audit(stage, folder, panel, entry.name))


def run(root):
    plan = read_json(root / "input/panel-plan.json")
    folders = [root / "blind" / str(i) for i in plan["blocks"]]
    def run_stage(action):
        def execute(folder):
            with (folder / f"panel-{action}.log").open("x") as log:
                subprocess.run([sys.executable,"-m",__spec__.name,str(root),action,folder.name],
                               stdout=log,stderr=subprocess.STDOUT,check=True)
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(execute, folders))
    source = root / "input/source-inputs.sha256"
    verify(source)
    run_stage("screen")
    for f in folders:
        meta = read_json(f/"freeze.json")
        if (meta["first"], meta["last"]) != tuple(plan["ranges"][int(f.name)]):
            raise ValueError("block does not match preregistration")
    inputs = root / "blind/seed-inputs.sha256"
    ledger(inputs,[f/n for f in folders for n in ("freeze.json","phase-screen.json")])
    verify(source)
    run_stage("predict")
    verify(source)
    verify(inputs)
    outputs = root / "blind/sealed-predictions.sha256"
    ledger(outputs,[p for f in folders for p in (f/"discovery.json",f/"ablation.json",f/"target-ablation.json",*f.glob("replay-*.json"))])
    run_stage("score")
    verify(source)
    verify(inputs)
    verify(outputs)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("action",choices=["all","screen","predict","score"])
    parser.add_argument("index",type=int,nargs="?")
    args=parser.parse_args()
    if args.action=="all":
        run(args.root)
    else:
        block(args.action,args.root,args.index)
