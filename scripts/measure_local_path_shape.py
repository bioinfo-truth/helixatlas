"""Measure the registered M1.4 panel in fresh, single-process Linux workers."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import signal
import subprocess
import sys
import time

WALL_SECONDS = 15
RSS_LIMIT_KIB = 1024 * 1024
REPEATS = 3

# Install before imports in the worker. The audited project command and dependencies
# use no native process creation. The single worker's kernel RSS high-water is the tree peak.
SINGLE_PROCESS = """
import sys

def single_process(event, args):
    if event in {"os.fork", "os.forkpty", "os.posix_spawn", "os.system", "os.exec",
                 "os.spawn", "os.startfile", "subprocess.Popen"}:
        raise RuntimeError("the timed worker must remain a single process")

sys.addaudithook(single_process)
"""

WORKER = SINGLE_PROCESS + """
import runpy

runpy.run_module("helixatlas_sphere.local_path_shape", run_name="__main__", alter_sys=True)
"""


def _write_json(path: Path, data: dict) -> None:
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


def _limit_receipt(case: str, arm: str, limit: str) -> dict:
    return {"case": case, "morphology": arm == "D", "status": "resource_unresolved",
            "retained": [], "limit": limit}


def _measure(command: list, out: Path, err: Path, cpu: int, *,
             wall_limit: float = WALL_SECONDS, rss_limit: int = RSS_LIMIT_KIB) -> dict:
    def configure() -> None:
        # RSS is bounded above by address space for this single-worker command.
        # This intentionally may stop an address-space-heavy job below the RSS cap.
        cap_bytes = rss_limit * 1024
        resource.setrlimit(resource.RLIMIT_AS, (cap_bytes, cap_bytes))
        os.sched_setaffinity(0, {cpu})

    env = os.environ | dict.fromkeys((
        "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
        "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS",
    ), "1")
    env["PYTHONHASHSEED"] = "0"
    with out.open("xb") as stdout, err.open("xb") as stderr:
        start = time.monotonic_ns()
        child = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env,
                                 start_new_session=True, preexec_fn=configure)
        deadline = start + int(wall_limit * 1_000_000_000)
        killed = False
        while True:
            pid, status, usage = os.wait4(child.pid, os.WNOHANG)
            now = time.monotonic_ns()
            if pid:
                break
            if now >= deadline:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                killed = True
                _, status, usage = os.wait4(child.pid, 0)
                now = time.monotonic_ns()
                break
            time.sleep(min(0.001, (deadline - now) / 1_000_000_000))
        child.returncode = os.waitstatus_to_exitcode(status)
    limit = None
    if killed or now >= deadline:
        limit = "wall_clock"
    elif usage.ru_maxrss >= rss_limit:
        limit = "peak_rss"
    elif child.returncode and ("MemoryError" in err.read_text() or "Errno 12" in err.read_text()):
        limit = "address_space"
    return {"wall_ns": now - start, "peak_tree_rss_kib": usage.ru_maxrss,
            "user_cpu_seconds": usage.ru_utime, "system_cpu_seconds": usage.ru_stime,
            "exit_status": child.returncode, "limit": limit}


def run(panel: Path, output: Path) -> None:
    case_ids = json.loads(panel.read_text())["cases"]
    if not 1 <= len(case_ids) <= 6 or len(set(case_ids)) != len(case_ids) or any(
        Path(case).name != case or not case.isalnum() for case in case_ids
    ):
        raise ValueError("invalid registered case schedule")
    output.mkdir(parents=True)
    cpu = min(os.sched_getaffinity(0))
    cpu_info = Path("/proc/cpuinfo").read_text().splitlines()
    model = next(line.split(":", 1)[1].strip() for line in cpu_info if line.startswith("model name"))
    rows = []
    measurements = {
        "linux": platform.release(), "cpu": model, "machine": platform.machine(), "cpu_affinity": [cpu],
        "python": platform.python_version(), "threads": 1, "wall_limit_seconds": WALL_SECONDS,
        "rss_limit_kib": RSS_LIMIT_KIB, "address_space_limit_bytes": RSS_LIMIT_KIB * 1024,
        "repeats": REPEATS, "wall_clock": "monotonic_ns", "rss": "wait4.ru_maxrss",
        "panel": str(panel), "cases": case_ids, "runs": rows,
    }
    predictions = {case: {} for case in case_ids}
    completed = {}
    for trial in range(1, REPEATS + 1):
        for index, case in enumerate(case_ids):
            order = ("C", "D") if (trial + index) % 2 else ("D", "C")
            for arm in order:
                prefix = output / f"{case}.{arm}.{trial}"
                out, err = Path(f"{prefix}.json"), Path(f"{prefix}.stderr")
                command = [sys.executable, "-c", WORKER, str(panel), case]
                if arm == "D":
                    command.append("--morphology")
                metrics = _measure(command, out, err, cpu)
                run_row = {"case": case, "arm": arm, "trial": trial, "order_in_pair": order.index(arm) + 1,
                           "stdout": out.name, "stderr": err.name, **metrics}
                rows.append(run_row)
                key = case, arm
                if metrics["limit"]:
                    row = _limit_receipt(case, arm, metrics["limit"])
                    predictions[case][arm] = row
                    run_row["status"] = row["status"]
                elif metrics["exit_status"]:
                    _write_json(output / "resources.json", measurements)
                    raise RuntimeError(f"worker failed: {err}")
                else:
                    body = out.read_bytes()
                    row = json.loads(body)
                    run_row.update(status=row["status"], work=row["work"],
                                   stdout_sha256=hashlib.sha256(body).hexdigest())
                    if completed.setdefault(key, body) != body:
                        _write_json(output / "resources.json", measurements)
                        raise RuntimeError(f"worker produced inconsistent cold-start evidence: {out}")
                    if predictions[case].get(arm, {}).get("status") != "resource_unresolved":
                        predictions[case][arm] = row
                _write_json(output / "resources.json", measurements)
    packed = json.dumps(predictions, separators=(",", ":"), sort_keys=True).encode()
    (output / "predictions.json.gz").write_bytes(gzip.compress(packed, mtime=0))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("output", type=Path, help="fresh output directory")
    args = parser.parse_args()
    run(args.panel, args.output)


if __name__ == "__main__":
    main()
