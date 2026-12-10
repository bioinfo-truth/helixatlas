"""Cold-start C/D runner and immutable run receipt for the #141 panel."""

import argparse
import fcntl
import hashlib
import importlib.metadata
import json
import math
import os
import re
import signal
import subprocess
import sys
import sysconfig
import tomllib
from pathlib import Path
from time import perf_counter, sleep

from scripts.xt2_sample_contract import (
    CASE_COUNT, CASE_RSS_KIB, CASE_SECONDS, INPUT_BYTES, PROTOTYPE, REPEATS, RUN_BYTES, SCHEMA,
    TOTAL_SECONDS, decode_observation, digest, encoded, validate,
)

ROOT = Path(__file__).resolve().parents[1]
RUN_SCHEMA = "xt2-sample-m1b-run-v3"
OUTPUT_BYTES = 12 * 1024 * 1024
OUTPUT_RESERVE = OUTPUT_BYTES + 1024 * 1024
ABORT_REASONS = {"total_wall_limit", "total_storage_limit", "infrastructure_failure"}
INFRASTRUCTURE_FAILURES = {"worker_failure", "invalid_worker_output", "worker_start_failure"}
CASE_FAILURES = INFRASTRUCTURE_FAILURES | {
    "case_rss_limit", "case_wall_limit", "total_wall_limit", "total_storage_limit",
    "case_cpu_limit", "case_file_limit",
}
INVALID_OUTPUT_ERRORS = (KeyError, ValueError, TypeError, OverflowError, RecursionError)
PREDICTION_FIELDS = {
    "arm", "status", "reason", "checks", "skipped", "expansions", "structure_checks", "region_order",
    "possible_label_changing_unprocessed", "hypotheses", "paths", "domains", "start_support",
    "bracketed_start_support", "molecule_count", "skeleton_count", "assignment_rule", "region_count",
    "candidate_states", "verification_count", "composition_states", "sphere", "source_ledger", "flow", "work",
}
METRICS = {
    "index_and_constraints_s", "embedding_s", "morphology_s", "search_and_verification_s",
    "paired_verifier_s", "import_s", "read_decode_s", "worker_rss_kib", "user_cpu_s", "system_cpu_s",
}
PREDICTOR_FILES = (
    "scripts/xt2_sample_contract.py",
    "scripts/xt2_sample_worker.py",
    "helixatlas_path/xt2_sample.py",
    "helixatlas_path/xt2_m1_prototype.py",
    "pilot.py",
    "vectorizers.py",
)
CONTROL_FILES = (
    "docs/xt2-sample-m1b-preregistration.md", "scripts/xt2_sample_run.py",
    "scripts/xt2_sample_generate.py", "scripts/xt2_sample_reference.py", "scripts/xt2_sample_score.py",
    "uv.lock",
)


def sha_file(path):
    return digest(path.read_bytes())


def source_hashes():
    sphere = sorted((ROOT / "helixatlas_sphere").glob("*.py"))
    files = PREDICTOR_FILES + CONTROL_FILES + tuple(str(path.relative_to(ROOT)) for path in sphere)
    return {name: sha_file(ROOT / name) for name in files}


def read_manifest(panel, *, study=True):
    raw = (panel / "manifest.json").read_bytes()
    wire = decode_observation(raw)
    if set(wire) != {"schema", "samples"} or wire["schema"] != SCHEMA:
        raise ValueError("invalid input manifest")
    rows = wire["samples"]
    if not rows or (study and len(rows) != CASE_COUNT):
        raise ValueError("incorrect frozen panel size")
    ids = []
    for row in rows:
        if set(row) != {"id", "sha256"} or not re.fullmatch("[0-9a-f]{32}", row["id"]):
            raise ValueError("invalid sample manifest row")
        ids.append(row["id"])
        sample = panel / "input" / (row["id"] + ".json")
        if sample.is_symlink() or not sample.is_file() or sample.stat().st_size > INPUT_BYTES:
            raise ValueError("invalid sample file")
        data = sample.read_bytes()
        validate(decode_observation(data))
        if digest(data) != row["sha256"]:
            raise ValueError("sample hash mismatch")
    if ids != sorted(set(ids)):
        raise ValueError("manifest order or identity collision")
    if {path.name for path in (panel / "input").iterdir()} != {identity + ".json" for identity in ids}:
        raise ValueError("unexpected anonymous input file set")
    return digest(raw), rows


def check_freeze(panel):
    fingerprint, rows = read_manifest(panel)
    path = panel / "freeze.json"
    frozen = decode_observation(path.read_bytes())
    if frozen["input_manifest_sha256"] != fingerprint or frozen["sources"] != source_hashes():
        raise ValueError("frozen inputs or method changed")
    if set(frozen) != {"schema", "base", "sources", "input_manifest_sha256", "scoring_sha256"}:
        raise ValueError("unexpected freeze fields")
    if (frozen["schema"] != SCHEMA or frozen["base"] != PROTOTYPE
            or not re.fullmatch("[0-9a-f]{64}", frozen["scoring_sha256"])):
        raise ValueError("incorrect freeze schema or base")
    return frozen, rows


def schedule(rows):
    for case_index, row in enumerate(rows):
        for repetition in range(REPEATS):
            order = "CD" if (case_index + repetition) % 2 == 0 else "DC"
            for arm in order:
                yield f"{row['id']}-{repetition}-{arm}", {
                    "sample": row["id"], "repetition": repetition, "order": order, "arm": arm,
                    "input_sha256": row["sha256"],
                }


def check_revision(panel, frozen, rows, commit):
    """Bind the claimed Git revision to the tracked freeze, anonymous inputs and sources."""
    if not isinstance(commit, str) or not re.fullmatch("[0-9a-f]{40}", commit):
        raise ValueError("invalid run commit")
    tracked = list(frozen["sources"])
    tracked.extend(str(path.resolve().relative_to(ROOT)) for path in (
        panel / "manifest.json", panel / "freeze.json",
        *(panel / "input" / (row["id"] + ".json") for row in rows),
    ))
    git = ["git", "--no-optional-locks", "--no-pager"]
    tree = subprocess.run([*git, "ls-tree", "-rz", commit, "--", *tracked],
                          cwd=ROOT, capture_output=True)
    if tree.returncode or subprocess.run([*git, "merge-base", "--is-ancestor", PROTOTYPE, commit],
                                         cwd=ROOT).returncode:
        raise ValueError("run commit is absent or does not descend from the fixed prototype")
    blobs = {}
    for entry in tree.stdout.decode().split("\0")[:-1]:
        fields, path = entry.split("\t", 1)
        mode, kind, identity = fields.split()
        if kind != "blob" or mode not in {"100644", "100755"}:
            raise ValueError("invalid run commit file type")
        blobs[path] = identity
    if set(blobs) != set(tracked):
        raise ValueError("run commit does not contain the frozen inputs and method")
    for name, identity in blobs.items():
        data = (ROOT / name).read_bytes()
        blob = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        if blob != identity:
            raise ValueError("run commit does not bind the frozen inputs and method")


def nonnegative_number(value):
    if type(value) is int:
        return 0 <= value <= sys.float_info.max
    return type(value) is float and 0 <= value and math.isfinite(value)


def worker_output(data, arm):
    wire = decode_observation(data)
    if not isinstance(wire, dict) or set(wire) != {"prediction", "worker_metrics"}:
        raise ValueError("invalid worker output envelope")
    prediction, worker = wire["prediction"], wire["worker_metrics"]
    if (not isinstance(worker, dict) or set(worker) != METRICS
            or any(not nonnegative_number(value) for value in worker.values())
            or type(worker["worker_rss_kib"]) is not int or worker["worker_rss_kib"] == 0
            or not isinstance(prediction, dict) or prediction.get("arm") != arm
            or prediction.get("status") not in ("single", "multi", "unresolved", "resource_unresolved")
            or not isinstance(prediction.get("reason"), str)
            or set(prediction) - {"shape", "supporting_regions"} != PREDICTION_FIELDS
            or any(type(prediction[key]) is not list for key in (
                "checks", "skipped", "expansions", "structure_checks", "hypotheses", "region_order",
                "possible_label_changing_unprocessed",
            ))
            or any(type(prediction[key]) is not int or prediction[key] < 0 for key in (
                "molecule_count", "skeleton_count", "region_count", "candidate_states",
                "verification_count", "composition_states",
            ))
            or any(type(prediction[key]) is not dict for key in (
                "paths", "domains", "start_support", "bracketed_start_support", "sphere",
                "source_ledger", "flow", "work",
            ))):
        raise ValueError("invalid worker metrics or prediction envelope")
    return prediction, worker


def sandbox(arm, cpu, *worker_args):
    """Read-only mount allowlist. No repository, manifest, filenames or scoring data."""
    runtime = Path(sys.executable).resolve().parent.parent
    executable = "/runtime/bin/" + Path(sys.executable).resolve().name
    packages = sysconfig.get_path("purelib")
    command = [
        "/usr/bin/bwrap", "--unshare-all", "--die-with-parent", "--clearenv",
        "--ro-bind", "/usr", "/usr",
        "--symlink", "usr/lib", "/lib", "--symlink", "usr/lib64", "/lib64",
        "--ro-bind", str(runtime), "/runtime", "--ro-bind", packages, "/packages",
        "--ro-bind", "/etc/fonts", "/etc/fonts",
        "--dev", "/dev", "--proc", "/proc", "--tmpfs", "/tmp", "--chdir", "/tmp",
        "--setenv", "HOME", "/tmp", "--setenv", "MPLCONFIGDIR", "/tmp",
        "--setenv", "OPENBLAS_NUM_THREADS", "1", "--setenv", "OMP_NUM_THREADS", "1",
        "--setenv", "MKL_NUM_THREADS", "1", "--setenv", "NUMBA_NUM_THREADS", "1",
        "--setenv", "XT2_CPU", str(cpu),
    ]
    sphere = sorted((ROOT / "helixatlas_sphere").glob("*.py"))
    for name in (*PREDICTOR_FILES, *(str(path.relative_to(ROOT)) for path in sphere)):
        command.extend(["--ro-bind", str(ROOT / name), "/method/" + name])
    return command + [
        "--", executable, "-I", "-S", "-B", "-c",
        "import runpy, sys; sys.path[:0] = ['/method', '/packages']; "
        "runpy.run_module('scripts.xt2_sample_worker', run_name='__main__')", arm, *worker_args,
    ]


def tree_rss(pid):
    """Sample concurrent RSS for the whole worker tree via procfs."""
    resident = 0
    pending = [pid]
    while pending:
        child = pending.pop()
        proc = Path("/proc") / str(child)
        try:
            for line in (proc / "status").read_text().splitlines():
                if line.startswith("VmRSS:"):
                    resident += int(line.split()[1])
                    break
            for task in (proc / "task").iterdir():
                pending.extend(int(value) for value in (task / "children").read_text().split())
        except (FileNotFoundError, ProcessLookupError):
            continue
    return resident


def sync_file(path, data):
    with path.open("xb") as handle:
        handle.write(data)
        handle.flush()
        os.fsync(handle.fileno())


def watchdog_failure(peak, dispatch, decision, output_bytes, remaining_bytes):
    if peak > CASE_RSS_KIB:
        return "case_rss_limit"
    case_deadline = dispatch + CASE_SECONDS
    if decision > min(case_deadline, TOTAL_SECONDS):
        return "case_wall_limit" if case_deadline <= TOTAL_SECONDS else "total_wall_limit"
    if output_bytes > remaining_bytes - OUTPUT_RESERVE:
        return "total_storage_limit"
    return None


def parsed_failure(peak, wall, decision):
    if peak > CASE_RSS_KIB:
        return "case_rss_limit"
    if wall > CASE_SECONDS:
        return "case_wall_limit"
    if decision > TOTAL_SECONDS:
        return "total_wall_limit"
    return None


def exit_failure(code):
    return {
        -signal.SIGXCPU: "case_cpu_limit", -signal.SIGXFSZ: "case_file_limit",
        128 + signal.SIGXCPU: "case_cpu_limit", 128 + signal.SIGXFSZ: "case_file_limit",
    }.get(code, "worker_failure")


def batch_abort(previous, dispatch, remaining_bytes):
    if previous:
        return previous
    if dispatch >= TOTAL_SECONDS:
        return "total_wall_limit"
    if remaining_bytes < 2 * OUTPUT_RESERVE:
        return "total_storage_limit"
    return None


def run_case(sample, out, arm, cpu, input_sha, *, clock_origin, dispatch, remaining_bytes, worker_args=()):
    def elapsed():
        return perf_counter() - clock_origin

    peak = 0
    failure = None
    phase = None
    extra = {}
    prediction_path = out.with_suffix(".json")
    error_path = out.with_suffix(".stderr")
    with (
        os.fdopen(os.memfd_create("observation", os.MFD_ALLOW_SEALING), "w+b") as infile,
        os.fdopen(os.memfd_create("result"), "w+b") as stdout,
        os.fdopen(os.memfd_create("diagnostics"), "w+b") as stderr,
        sample.open("rb") as frozen_input,
    ):
        # Anonymous descriptors carry no file name, sample identifier or run directory.
        wire = frozen_input.read(INPUT_BYTES + 1)
        if digest(wire) != input_sha or len(wire) > INPUT_BYTES:
            raise ValueError("input changed before case start")
        infile.write(wire)
        infile.seek(0)
        # Linux F_ADD_SEALS and the WRITE/GROW/SHRINK/SEAL mask. Some
        # Python builds omit these names even when the kernel supports them.
        fcntl.fcntl(infile, getattr(fcntl, "F_ADD_SEALS", 1033), 0xF)
        ingress = elapsed() - dispatch
        try:
            process = subprocess.Popen(sandbox(arm, cpu, *worker_args), stdin=infile, stdout=stdout, stderr=stderr,
                                       start_new_session=True)
        except OSError as error:
            process = None
            phase = "start"
            failure = "worker_start_failure"
            stderr.write(f"{type(error).__name__} (errno {error.errno})\n".encode())
        while process is not None and process.poll() is None:
            peak = max(peak, tree_rss(process.pid))
            observed_bytes = os.fstat(stdout.fileno()).st_size + os.fstat(stderr.fileno()).st_size
            decision = elapsed()
            failure = watchdog_failure(peak, dispatch, decision, observed_bytes, remaining_bytes)
            if failure:
                phase = "watchdog"
                extra["watchdog_output_bytes"] = observed_bytes
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    extra["watchdog_signal"] = "process_gone"
                else:
                    extra["watchdog_signal"] = "sent"
                process.wait()
                break
            sleep(0.01)
        write_started = elapsed()
        stdout.seek(0)
        stderr.seek(0)
        sync_file(prediction_path, stdout.read())
        sync_file(error_path, stderr.read())

    persisted = elapsed()
    wall = persisted - dispatch
    worker = {}
    scientific_sha = None
    returncode = process.returncode if process is not None else None
    if returncode and failure is None:
        phase = "exit"
        failure = exit_failure(returncode)
    if failure is None:
        try:
            prediction, worker = worker_output(prediction_path.read_bytes(), arm)
            scientific_sha = digest(encoded(prediction))
            phase = "parsed"
        except INVALID_OUTPUT_ERRORS:
            worker = {}
            phase = "parse"
            failure = "invalid_worker_output"
    if phase != "watchdog":
        decision = elapsed()
    combined_peak = max(peak, worker.get("worker_rss_kib", 0))
    if phase == "parsed":
        failure = parsed_failure(combined_peak, wall, decision)
    return {
        "arm": arm, "input_sha256": input_sha, "wall_s": wall, "tree_peak_rss_kib": combined_peak,
        "sampled_tree_peak_rss_kib": peak, "phase": phase, "dispatch_s": dispatch, "decision_s": decision,
        "output_started_s": write_started, "persisted_s": persisted,
        "attempted": True, "returncode": returncode, "failure": failure, "prediction_sha256": scientific_sha,
        "ingress_read_hash_s": ingress, "durable_output_s": persisted - write_started,
        "stdout_sha256": sha_file(prediction_path), "stderr_sha256": sha_file(error_path),
        "metrics": worker, **extra,
    }


def locked_versions():
    packages = {"biopython", "matplotlib", "networkx", "numba", "numpy", "scipy", "scikit-learn", "umap-learn"}
    with (ROOT / "uv.lock").open("rb") as handle:
        return {item["name"]: item["version"] for item in tomllib.load(handle)["package"]
                if item["name"] in packages}


def runtime_versions():
    pins = locked_versions()
    installed = {name: importlib.metadata.version(name) for name in pins}
    if sys.version_info[:3] != (3, 13, 15) or installed != pins:
        raise ValueError("runtime differs from the frozen Python and dependency lock")
    return installed


def run(panel, output):
    if panel.resolve() == output.resolve() or panel.resolve() in output.resolve().parents:
        raise ValueError("output must be separate from frozen inputs")
    frozen, rows = check_freeze(panel)
    versions = runtime_versions()
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    check_revision(panel, frozen, rows, commit)
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    output.mkdir()
    started = perf_counter()
    sync_file(output / "run.json", encoded({
        "schema": RUN_SCHEMA, "commit": commit, "base": PROTOTYPE, "input_manifest_sha256":
        frozen["input_manifest_sha256"], "freeze_sha256": sha_file(panel / "freeze.json"),
        "host": list(os.uname()), "cpu": cpu, "cpu_model": next(
            (line for line in Path("/proc/cpuinfo").read_text().splitlines() if line.startswith("model name")),
            "unavailable"
        ), "load_start": list(os.getloadavg()), "python": sys.version, "dependencies": versions,
        "threads": 1, "cold_start": "fresh process; shared OS page cache", "rss_poll_s": 0.01,
    }))
    execution = []
    abort = None
    for scope, identity in schedule(rows):
        sample = panel / "input" / (identity["sample"] + ".json")
        remaining_bytes = RUN_BYTES - sum(path.stat().st_size for path in output.iterdir())
        dispatch = perf_counter() - started
        abort = batch_abort(abort, dispatch, remaining_bytes)
        if abort:
            receipt = {"attempted": False, "failure": abort, "phase": "not_started", "dispatch_s": dispatch}
        else:
            receipt = run_case(sample, output / scope, identity["arm"], cpu, identity["input_sha256"],
                               clock_origin=started, dispatch=dispatch, remaining_bytes=remaining_bytes)
            if receipt["failure"] in INFRASTRUCTURE_FAILURES:
                abort = "infrastructure_failure"
        receipt.update(identity)
        sync_file(output / (scope + ".receipt"), encoded(receipt))
        execution.append(scope)
    artifacts = {path.name: sha_file(path) for path in sorted(output.iterdir())}
    sync_file(output / "seal.json", encoded({
        "schema": RUN_SCHEMA, "run": artifacts, "execution_order": execution,
        "elapsed_s": perf_counter() - started, "load_end": list(os.getloadavg()), "abort": abort,
    }))
    directory = os.open(output, os.O_DIRECTORY)
    try:
        os.fsync(directory)
    finally:
        os.close(directory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("verify", "run"))
    parser.add_argument("panel", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    args = parser.parse_args()
    if args.action == "verify":
        frozen, rows = check_freeze(args.panel)
        print(json.dumps({"input_manifest_sha256": frozen["input_manifest_sha256"], "samples": len(rows),
                          "freeze_sha256": sha_file(args.panel / "freeze.json")}, sort_keys=True))
    elif args.output is not None:
        run(args.panel, args.output)
    else:
        parser.error("run requires a new output directory")
