"""Reproduce #140 as a standalone evaluation of the exact #137 search.

Run prepare, measure, then score. The arm sandbox receives only the installed
interpreter, two library directories, arm.py, its anonymous input and a fresh
output directory. The scoring directory and controls never enter that mount.
"""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
from time import perf_counter

PIN = "60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5"
INPUTS = ["synthetic/input/R1.fastq", "synthetic/input/R2.fastq"]
BASELINE_HASHES = [
    "3597f73b7c6efffc82c68d7443db2b5848f43f8915550e6cab42ad97c02a4477",
    "ac2e9526845ab50cb2e7f8fb7595d5f326952c01129de413985e8ba973fd895c",
]
ARM_ORDER = ("CD", "DC", "CD", "DC")
TIMEOUT = 90
DNA = "ACGT"


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as stream:
        json.dump(value, stream, sort_keys=True, separators=(",", ":"))
        stream.write("\n")


def read_json(path):
    return json.loads(path.read_text())


def digest(data):
    return sha256(data).hexdigest()


def rc(text):
    return text.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def block(family, name, size):
    rng = random.Random(f"helixatlas-140/{family}/{name}")
    endpoint = DNA[int(name[-1])] if name[-1].isdigit() else None
    middle = "".join(rng.choices(DNA, k=size - 2))
    return (endpoint or rng.choice(DNA)) + middle + (endpoint or rng.choice(DNA))


def family_paths(family, level):
    flank = lambda name: block(family, name, 420)
    if family == "parallel":
        widths, lengths, joins = [level + 1], [180], []
    elif family == "short_series":
        widths, lengths, joins = [2] * (level + 1), [175] * (level + 1), [72] * level
    else:
        widths, lengths, joins = [level + 1] * 2, [175] * 2, [510]

    def stitch(choices):
        chunks = [flank("left")]
        for i, (choice, size) in enumerate(zip(choices, lengths)):
            if i:
                chunks.append(block(family, f"join-{i}x", joins[i - 1]))
            chunks.append(block(family, f"section-{i}-arm-{choice}", size))
        return "".join(chunks) + flank("right")

    domain = [stitch(choice) for choice in product(*(range(width) for width in widths))]
    # Physical fragments sample coupled paths. The oracle keeps every observed
    # feasible recombination even when it differs from these hidden couplings.
    templates = [stitch([choice % width for width in widths]) for choice in range(max(widths))]
    shape = {
        "split_vertices": len(widths), "rejoin_vertices": len(widths),
        "outgoing_branch_arms": sum(widths), "domain_paths": len(domain),
    }
    return domain, templates, shape


def make_pairs(package, templates, depth, family):
    candidates = [(template, start) for template in templates for start in range(len(template) - 349)]
    anchors = [(template, start) for template in templates
               for start in sorted(set(range(0, len(template) - 349, 23)) | {len(template) - 350})]
    distinct_rest = sorted(set(candidates) - set(anchors))
    rng = random.Random(f"helixatlas-140-sampling/{family}")
    rng.shuffle(distinct_rest)
    starts = (anchors + distinct_rest)[:depth]
    assert len(starts) == depth and set(anchors) <= set(starts)
    masked_ids = list(range(depth))
    rng.shuffle(masked_ids)
    r1, r2 = (package / path for path in INPUTS)
    r1.parent.mkdir(parents=True)
    with r1.open("x") as first, r2.open("x") as second:
        for (template, start), label in zip(starts, masked_ids):
            for mate, read, stream in (
                (1, template[start:start + 150], first),
                (2, rc(template[start + 200:start + 350]), second),
            ):
                stream.write(f"@fragment{label:05d}/{mate}\n{read}\n+\n{'I' * 150}\n")


def read_pairs(package):
    def reads(path):
        with path.open() as stream:
            while header := stream.readline().strip():
                sequence = stream.readline().strip()
                assert stream.readline().strip() == "+"
                assert len(stream.readline().strip()) == len(sequence) == 150
                yield header[1:-2], sequence
    for (first, r1), (second, r2) in zip(*(reads(package / path) for path in INPUTS), strict=True):
        assert first == second
        yield first, r1, rc(r2)


def observed_domain(pairs, k, max_paths=64):
    edges = {read[start:start + k] for _, *mates in pairs for read in mates
             for start in range(len(read) - k + 1)}
    incoming, outgoing = Counter(), defaultdict(list)
    for edge in sorted(edges):
        outgoing[edge[:-1]].append(edge[1:])
        incoming[edge[1:]] += 1
    roots = sorted(set(outgoing) - set(incoming))
    pending = [(root, root, frozenset({root})) for root in roots]
    paths = []
    while pending:
        node, text, visited = pending.pop()
        if successors := outgoing.get(node):
            for following in successors:
                assert following not in visited, "Reference observed a cycle"
                pending.append((following, text + following[-1], visited | {following}))
        else:
            paths.append(text)
            assert len(paths) <= max_paths, "Reference proof budget exhausted"
    covered = {path[start:start + k] for path in paths for start in range(len(path) - k + 1)}
    assert covered == edges, "Reference must account for every observed k-mer edge"
    return sorted(paths), {
        "split_vertices": sum(len(to) > 1 for to in outgoing.values()),
        "rejoin_vertices": sum(degree > 1 for degree in incoming.values()),
        "outgoing_branch_arms": sum(len(to) for to in outgoing.values() if len(to) > 1),
        "domain_paths": len(paths),
    }


def starts(text, query):
    cursor = 0
    while (found := text.find(query, cursor)) >= 0:
        yield found
        cursor = found + 1


def oracle(pairs, paths):
    by_id = {digest(path.encode()): path for path in paths}
    nodes = {key: {text[i:i + 30] for i in range(len(text) - 29)}
             for key, text in by_id.items()}
    unassigned = set(nodes)
    components = []
    while unassigned:
        frontier = [unassigned.pop()]
        group = set(frontier)
        while frontier:
            anchor = frontier.pop()
            added = {key for key in unassigned if nodes[anchor] & nodes[key]}
            frontier.extend(added)
            group.update(added)
            unassigned.difference_update(added)
        components.append(group)
    targets = {}
    for target, r1, r2 in pairs:
        legal = {}
        for path_hash, path in by_id.items():
            placements = [[left, right, right - left + 150]
                          for left in starts(path, r1) for right in starts(path, r2)
                          if 325 <= right - left + 150 <= 375]
            if placements:
                legal[path_hash] = placements
        compatible = set(legal)
        relevant = set().union(*(group for group in components if compatible & group))
        label = {0: "insufficient", 1: "unique"}.get(len(legal), "opaque" if compatible == relevant else "set")
        assert target not in targets, target
        targets[target] = {"label": label, "placements": legal}
    return targets


def prepare(data, baseline):
    data.mkdir()
    registered = [("baseline", 0, 1200)]
    registered += [(family, level, depth)
                   for family in ("parallel", "short_series", "long_corridor")
                   for level, depth in [(1, 600), (2, 600), (2, 1200)]]
    cases = []
    for family, level, depth in registered:
        t = perf_counter()
        name = "baseline" if not level else f"{family}-{level}-{depth}"
        package = data / "packages" / name
        spec = None
        if level:
            declared, templates, spec = family_paths(family, level)
            make_pairs(package, templates, depth, family)
        else:
            (package / INPUTS[0]).parent.mkdir(parents=True)
            for path in INPUTS:
                shutil.copyfile(baseline / path, package / path)
        input_hashes = [digest((package / path).read_bytes()) for path in INPUTS]
        if not level:
            assert input_hashes == BASELINE_HASHES
        with (package / "SHA256SUMS").open("x") as stream:
            for path, hash_value in zip(INPUTS, input_hashes, strict=True):
                stream.write(f"{hash_value}  {path}\n")
        pairs = list(read_pairs(package))
        assert len(pairs) == depth
        paths, observed = observed_domain(pairs, 31)
        corroborating_paths, _ = observed_domain(pairs, 25)
        assert paths == corroborating_paths, f"k=25/31 reference disagreement: {name}"
        if level:
            assert paths == sorted(declared) and spec == observed, (name, spec, observed)
        targets = oracle(pairs, paths)
        reference = data / "scoring" / f"{name}.json"
        write_json(reference, {"case": name, "targets": targets})
        # Directory and file digests freeze the inputs before arm launch.
        receipt = {"case": name, "family": family, "level": level,
                   "depth": depth, "shape": observed, "input_sha256": dict(zip(INPUTS, input_hashes)),
                   "reference_sha256": digest(reference.read_bytes()), "reference_seconds": perf_counter() - t,
                   "reference_labels": dict(Counter(target["label"] for target in targets.values()))}
        cases.append(receipt)
    write_json(data / "cases.json", cases)


def evict_inputs(package):
    for path in [*INPUTS, "SHA256SUMS"]:
        with (package / path).open("rb") as stream:
            os.fsync(stream.fileno())
            os.posix_fadvise(stream.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)


def measure(data, code, cpu):
    cases = read_json(data / "cases.json")
    environment = dict(os.environ)
    for variable in (
        "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
    ):
        environment[variable] = "1"
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    executable = code / ".venv/bin/python"
    home = executable.resolve().parent.parent
    home_alias = executable.readlink().parent.parent
    mounts = [
        "--ro-bind", "/usr", "/usr", "--symlink", "usr/bin", "/bin",
        "--symlink", "usr/lib", "/lib", "--symlink", "usr/lib64", "/lib64",
        "--proc", "/proc", "--dev", "/dev", "--tmpfs", "/tmp",
        "--unshare-net",
        "--ro-bind", str(home), str(home),
        "--ro-bind", str(home), str(home_alias),
        "--ro-bind", str(code / ".venv"), str(code / ".venv"),
        "--ro-bind", str(code / "helixatlas_path"), "/code/helixatlas_path",
        "--ro-bind", str(code / "helixatlas_sphere"), "/code/helixatlas_sphere",
        "--ro-bind", str(code / "pilot.py"), "/code/pilot.py",
        "--ro-bind", str(code / "vectorizers.py"), "/code/vectorizers.py",
        "--ro-bind", str(Path(__file__).with_name("arm.py")), "/arm.py",
        "--setenv", "PYTHONPATH", "/code", "--setenv", "MPLCONFIGDIR", "/tmp/mpl",
        "--setenv", "HOME", "/tmp",
        "--chdir", "/code",
    ]
    receipts = data / "runs.jsonl"
    results = data / "predictions"
    results.mkdir()
    start_all = perf_counter()
    with receipts.open("x", buffering=1) as log:
        for case in cases:
            name = case["case"]
            package = data / "packages" / name
            for repeat, order in enumerate(ARM_ORDER, start=1):
                for view in order:
                    output = results / name / str(repeat) / view
                    output.mkdir(parents=True)
                    evict_inputs(package)
                    start = perf_counter()
                    record = {"case": name, "repeat": repeat, "order": order, "arm": view}
                    try:
                        completed = subprocess.run(
                            ["taskset", "-c", str(cpu), "bwrap", "--die-with-parent", *mounts,
                             "--ro-bind", str(package), "/input", "--bind", str(output), "/output",
                             "--", str(executable), "/arm.py", view],
                            env=environment, capture_output=True, text=True, timeout=TIMEOUT,
                        )
                    except subprocess.TimeoutExpired:
                        record["error"] = "wall_timeout"
                    else:
                        if completed.returncode:
                            record["error"] = completed.stderr[-4000:]
                        else:
                            record.update(json.loads(completed.stdout))
                    record["wall_s"] = perf_counter() - start
                    if "error" not in record:
                        record["prediction_sha256"] = digest((output / "predictions.json").read_bytes())
                    log.write(json.dumps(record, sort_keys=True) + "\n")
                    if "error" in record and any(reason in record["error"] for reason in
                                                 ("bwrap:", "ModuleNotFoundError", "ImportError")):
                        raise RuntimeError(record["error"])
                print(f"{name} {repeat}/{len(ARM_ORDER)} {order}", flush=True)
                if perf_counter() - start_all >= 2700:
                    raise TimeoutError("Global measurement budget exhausted")


def summarize_target(prediction, mapping, reference):
    def convert(placements):
        return sorted([int(row[key]) for key in ("r1_offset", "r2_offset", "insert")] for row in placements)

    classes = sorted(mapping[path] for path in prediction["class"])
    placements = {mapping[path]: convert(rows) for path, rows in prediction["placements"].items()}
    legal = reference["placements"]
    actual = prediction["status"]
    exact = classes == sorted(legal) and placements == legal
    legal_placements = all(row in legal.get(path, [])
                           for path, rows in placements.items() for row in rows)
    if reference["label"] == "insufficient":
        outcome = "insufficient"
    elif not legal_placements:
        outcome = "wrong"
    elif actual == "unresolved":
        outcome = "unresolved"
    elif not exact:
        outcome = "wrong"
    elif reference["label"] == "opaque":
        outcome = "unresolved" if actual == "set_asserted" else "wrong"
    else:
        outcome = "correct"
    canonical = [actual, classes, placements, prediction.get("unresolved_reason")]
    return outcome, exact, legal_placements, canonical


def score(data, code, oracle_data):
    # Reload only the graph segment label map for native path IDs. The oracle
    # above calculates all legal sequences and placements independently.
    sys.path.insert(0, str(code))
    import helixatlas_path.xt2_m1_prototype as prototype

    cases = read_json(data / "cases.json")
    oracle_cases = {row["case"]: row for row in read_json(oracle_data / "cases.json")}
    runs = [json.loads(line) for line in (data / "runs.jsonl").read_text().splitlines()]
    table, all_targets = [], {}
    for case in cases:
        started = perf_counter()
        name = case["case"]
        package = data / "packages" / name
        reference_case = oracle_cases[name]
        for field in ("case", "family", "level", "depth", "shape", "input_sha256"):
            assert case[field] == reference_case[field], (name, field)
        path = oracle_data / "scoring" / f"{name}.json"
        assert digest(path.read_bytes()) == reference_case["reference_sha256"]
        truth = read_json(path)["targets"]
        active = [run for run in runs if run["case"] == name]
        assert len(active) == 2 * len(ARM_ORDER), name
        if any("error" in record for record in active):
            table.append({"case": name, "measurement_error": active})
            continue
        for run in active:
            path = data / "predictions" / name / str(run["repeat"]) / run["arm"] / "predictions.json"
            assert digest(path.read_bytes()) == run["prediction_sha256"]
        same_repeats = {arm: len({r["prediction_sha256"] for r in active if r["arm"] == arm}) == 1 for arm in "CD"}
        config = prototype.PrototypeConfig()
        graph = prototype.SegmentGraph.build(prototype.verify_inputs(package, config).fragments, config)
        mapping = {key: digest(seq.encode()) for key, seq in graph.path_sequences.items()}
        assert set(mapping.values()) == set().union(*(row["placements"] for row in truth.values()))
        scores, records = {}, {}
        for view in "CD":
            rows = read_json(data / "predictions" / name / "1" / view / "predictions.json")
            predictions = {row["prediction"]["fragment_id"]: row for row in rows}
            assert len(rows) == len(predictions) == len(truth) and predictions.keys() == truth.keys()
            summary = Counter({"denominator": len(rows)})
            by_target = {}
            for target, ref in truth.items():
                row = predictions[target]
                prediction = row["prediction"]
                outcome, exact, legal, canonical = summarize_target(prediction, mapping, ref)
                summary["illegal_placement_targets"] += not legal
                summary[outcome] += 1
                summary["complete_class_and_placements"] += exact
                summary[f"{ref['label']}_full"] += exact
                summary["resource_unresolved"] += bool(prediction["resource"].get("limit_reached"))
                summary["truncated"] += any("truncated" in reason for reason in row["incomplete_reasons"])
                for key in ("proposed_candidates", "expanded_candidates", "verification_requests", "cache_hits"):
                    summary[key] += row[key]
                by_target[target] = {"outcome": outcome, "exact": exact,
                                     "legal_placements": legal, "canonical": canonical}
            scores[view], records[view] = dict(summary), by_target
        for target in truth:
            all_targets.setdefault(name, {})[target] = {
                "label": truth[target]["label"], "C": records["C"][target], "D": records["D"][target],
            }
        pairs, transitions = [], Counter()
        exact_output_match, quality_differences = 0, []
        order_swaps = sum(c["request_order"] != d["request_order"] for c, d in zip(
            read_json(data / "predictions" / name / "1/C/predictions.json"),
            read_json(data / "predictions" / name / "1/D/predictions.json"), strict=True,
        ))
        for target in truth:
            c, d = records["C"][target], records["D"][target]
            transitions[f"{c['outcome']}→{d['outcome']}"] += 1
            if c == d:
                exact_output_match += 1
            else:
                quality_differences.append(target)
        metrics = ("wall_s", "tree_peak_kib", "load_s", "index_s", "search_other_s", "verify_s",
                   "embedding_s", "shape_s", "output_s")
        for repeat, order in enumerate(ARM_ORDER, start=1):
            c, d = (next(r for r in active if r["repeat"] == repeat and r["arm"] == arm) for arm in "CD")
            pairs.append({"repeat": repeat, "order": order, "metrics": {
                metric: {"C": c[metric], "D": d[metric], "delta_D_minus_C": d[metric] - c[metric],
                         "ratio_D_over_C": d[metric] / c[metric] if c[metric] else None}
                for metric in metrics
            }})
        table.append({"case": name, "scores": scores, "order_swaps": order_swaps,
                      "identical_repeats": same_repeats, "exact_output_matches": exact_output_match,
                      "quality_differences": quality_differences,
                      "same_quality": all(same_repeats.values()) and exact_output_match == len(truth),
                      "transitions": dict(transitions), "paired_repeats": pairs,
                      "scoring_seconds": perf_counter() - started})
    write_json(data / "paired_results.json", table)
    write_json(data / "target_comparison.json", all_targets)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "measure", "score"))
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--code", type=Path, required=True)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--oracle-data", type=Path)
    parser.add_argument("--cpu", type=int, default=min(os.sched_getaffinity(0)))
    args = parser.parse_args()
    data, code = args.data.resolve(), args.code.resolve()
    actual = subprocess.check_output(["git", "-C", code, "rev-parse", "HEAD"], text=True).strip()
    assert actual == PIN, actual
    subprocess.run(["git", "-C", code, "diff", "--quiet", "HEAD", "--",
                    "helixatlas_path", "helixatlas_sphere", "pilot.py", "vectorizers.py",
                    "uv.lock"], check=True)
    if args.stage == "prepare":
        prepare(data, args.baseline.resolve())
    elif args.stage == "measure":
        measure(data, code, args.cpu)
    else:
        score(data, code, args.oracle_data.resolve() if args.oracle_data else data)


if __name__ == "__main__":
    main()
