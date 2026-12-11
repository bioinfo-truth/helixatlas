"""No-target cgroup gate and serial command supervisor (issue 178 development only).

Invoke INSIDE a fresh systemd user service, not a normal shell. The outer
controller must debit its complete service interval plus other elapsed work
from the single shared ledger and preserve the stdout/stderr. No retry.
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import time

LIMIT = 1 << 30
STOP = {"max", "oom", "oom_kill", "oom_group_kill"}


def snapshot(group):
    return {
        "peak_bytes": int((group / "memory.peak").read_text()),
        "events": {k: int(v) for k, v in
                   map(str.split, (group / "memory.events").read_text().splitlines())},
    }


def emit(**row):
    print(json.dumps(row, sort_keys=True), flush=True)


def main():
    # First argument is a *stage* wall window, not a new project budget.
    seconds = int(sys.argv[1])
    command = sys.argv[2:]
    if not 0 < seconds < 900 or not command:
        raise ValueError("require stage deadline and command")
    started = time.monotonic()
    member = Path("/proc/self/cgroup").read_text().strip()
    if not member.startswith("0::/") or "\n" in member:
        raise RuntimeError("unified cgroup v2 required")
    group = Path("/sys/fs/cgroup") / member.removeprefix("0::/")
    limits = {key: (group / key).read_text().strip() for key in
              ("cpu.max", "memory.max", "memory.swap.max", "memory.oom.group")}
    quota, period = limits["cpu.max"].split()
    initial = snapshot(group)
    if (len(os.sched_getaffinity(0)) != 1 or quota == "max" or int(quota) > int(period)
            or limits["memory.max"] != str(LIMIT) or limits["memory.swap.max"] != "0"
            or limits["memory.oom.group"] != "1" or not (group / "cgroup.kill").exists()
            or any(initial["events"][k] for k in STOP) or initial["peak_bytes"] >= LIMIT):
        raise RuntimeError("whole-tree resource gate failed")
    emit(stage="gate", cgroup=str(group), affinity=sorted(os.sched_getaffinity(0)),
         limits=limits, stage_seconds=seconds, **initial)
    # Verify a nested process inherits the non-delegated service group.
    inherited = subprocess.check_output(
        ["/bin/sh", "-c", '/bin/sh -c "cat /proc/self/cgroup"'], text=True).strip()
    if inherited != member:
        raise RuntimeError("child cgroup differs")
    emit(stage="inherited", membership=inherited)
    process = subprocess.Popen(command, start_new_session=True)
    while True:
        state = snapshot(group)
        hit = state["peak_bytes"] >= LIMIT or any(
            state["events"][k] > initial["events"][k] for k in STOP)
        timed_out = time.monotonic() - started >= seconds
        if hit or timed_out:
            emit(stage="resource_stop", memory_limit=hit, time_limit=timed_out,
                 wall_s=time.monotonic() - started, **state)
            # Exit nonzero; systemd KillMode=control-group / OOMPolicy=kill
            # cleans the whole service, including any nested process groups.
            return 124
        status = process.poll()
        if status is not None:
            final = snapshot(group)
            elapsed = time.monotonic() - started
            descendants = set(map(int, (group / "cgroup.procs").read_text().split()))
            if (final["peak_bytes"] >= LIMIT
                    or any(final["events"][k] > initial["events"][k] for k in STOP)
                    or elapsed >= seconds or descendants != {os.getpid()}
                    or any(path.is_dir() for path in group.iterdir())):
                emit(stage="resource_stop", reason="final_limit_or_remaining_descendants",
                     wall_s=elapsed, **final)
                return 124
            emit(stage="end", exit=status, wall_s=elapsed, **final)
            return status
        time.sleep(0.025)


if __name__ == "__main__":
    sys.exit(main())
