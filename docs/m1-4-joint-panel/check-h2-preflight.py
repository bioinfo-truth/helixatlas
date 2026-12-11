"""Run the #176 public checks in a fresh, limited, delegated systemd service."""

import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time


BASE = "2346dbf9f01cb0a2f2e99cdd4a9c0126620aecd3"
MEMORY = 1 << 30
CHECK_SECONDS = 240
BUDGET_SECONDS = 300
STOP_EVENTS = {"max", "oom", "oom_kill", "oom_group_kill"}


def emit(**record):
    print(json.dumps(record, sort_keys=True), flush=True)


def snapshot(group):
    return {
        "peak_bytes": int((group / "memory.peak").read_text()),
        "events": {name: int(value) for name, value in
                   map(str.split, (group / "memory.events").read_text().splitlines())},
    }


def limit_hit(measurement, initial):
    return (measurement["peak_bytes"] >= MEMORY or any(
        measurement["events"][name] > initial["events"][name]
        for name in STOP_EVENTS
    ))


def run_check(label, command, group, initial, deadline):
    started = time.monotonic()
    if started >= deadline or limit_hit(snapshot(group), initial):
        raise RuntimeError(f"budget or memory limit reached before {label}")
    with subprocess.Popen(command, start_new_session=True) as child:
        while child.poll() is None:
            if time.monotonic() >= deadline or limit_hit(snapshot(group), initial):
                # The service's KillMode=control-group also covers other
                # process groups and the historical probe's delegated leaf.
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                emit(check=label, status="resource_stop", **snapshot(group))
                raise SystemExit(124)
            time.sleep(0.05)
        emit(check=label, exit=child.returncode, wall_s=time.monotonic() - started,
             **snapshot(group))
        if limit_hit(snapshot(group), initial):
            raise RuntimeError(f"memory limit reached during {label}")
        return child.returncode


def probe():
    from scripts.m1_4_joint_panel.supervision import build, cgroup_parent, probe as historical_probe

    with tempfile.TemporaryDirectory(prefix="h2-176-public-probe-") as tmp:
        root = Path(tmp)
        runtime = build(root, BASE)
        output = root / "probe"
        receipt = historical_probe(output, root, runtime, cgroup_parent())
        emit(probe_receipt=receipt, stdout=(output / "stdout").read_text(),
             stderr=(output / "stderr").read_text())
        return 0 if receipt["status"] == "completed" else 1


def main():
    started = time.monotonic()
    membership = Path("/proc/self/cgroup").read_text().strip()
    if not membership.startswith("0::/") or "\n" in membership:
        raise RuntimeError("unified cgroup v2 required")
    group = Path("/sys/fs/cgroup") / membership.removeprefix("0::/")
    cpu = sorted(os.sched_getaffinity(0))
    limits = {name: (group / name).read_text().strip() for name in (
        "cpu.max", "memory.max", "memory.swap.max", "memory.oom.group")}
    quota, period = limits["cpu.max"].split()
    if (len(cpu) != 1 or quota == "max" or int(quota) > int(period)
            or limits["memory.max"] != str(MEMORY)
            or limits["memory.swap.max"] != "0" or limits["memory.oom.group"] != "1"):
        raise RuntimeError(f"unexpected service constraints: {cpu=}, {limits=}")
    initial = snapshot(group)
    emit(check="service_gate", cgroup=str(group), cpu=cpu, limits=limits,
         wall_budget_s=BUDGET_SECONDS, check_window_s=CHECK_SECONDS, **initial)
    if any(initial["events"][name] for name in STOP_EVENTS):
        raise RuntimeError("resource event before gate")

    # This name is the historical supervisor's expected sibling leaf.
    supervisor = group / "helixatlas-172-supervisor"
    supervisor.mkdir()
    (supervisor / "cgroup.procs").write_text(str(os.getpid()))
    (group / "cgroup.subtree_control").write_text("+memory")
    if not (group / "cgroup.kill").exists():
        raise RuntimeError("missing whole-tree kill")
    uv = str(Path.home() / ".local/bin/uv")
    deadline = started + CHECK_SECONDS
    probe_status = run_check("no_target_probe", [uv, "run", "--frozen", "python", "-B",
        "-c", "import runpy,sys; sys.exit(runpy.run_path(sys.argv[1])['probe']())",
        str(Path(__file__).resolve())], group, initial, deadline)
    if probe_status:
        emit(check="service_end", elapsed_s=time.monotonic() - started,
             probe_exit=probe_status, test_exit=None, **snapshot(group))
        return probe_status
    test_status = run_check("unittest", [uv, "run", "--frozen", "python", "-m",
        "unittest", "discover", "-s", "tests", "-v"], group, initial, deadline)
    emit(check="service_end", elapsed_s=time.monotonic() - started,
         probe_exit=probe_status, test_exit=test_status, **snapshot(group))
    return test_status


if __name__ == "__main__":
    sys.exit(main())
