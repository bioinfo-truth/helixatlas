"""Allowlisted workers measured in dedicated memory-controller cgroup v2 leaves."""

from contextlib import contextmanager
from fractions import Fraction
from hashlib import file_digest, sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
from uuid import uuid4

from scripts.m1_4_small_batch.execution import PREDICTOR_FILES, THREAD_LIMITS, _bpf, prepare_runtime
from scripts.m1_4_small_batch.protocol import digest, git, read_json, utc, write_json

from .protocol import CONTRACT, CONTRACT_PATH, PACKAGE

MEMORY = CONTRACT["memory_bytes"]
RAW_STREAMS = ("stdout", "stderr")
CGROUP = Path("/sys/fs/cgroup")
PREDICT_FILES = ["helixatlas_sphere/" + name for name in (*PREDICTOR_FILES, "cross_region_joint.py")]
SCORE_FILES = [
    f"{PACKAGE}/{name}" for name in ("__init__.py", "protocol.py", "scoring.py", "audit.py", "worker.py")
] + [CONTRACT_PATH] + [
    "scripts/m1_4_small_batch/" + name for name in ("__init__.py", "protocol.py", "reference.py",
                                                  "joint_reference.py", "scoring.py")
]
BOOT = '''
import runpy, sys
sys.path[:0] = ["/app", "/python/dependencies"]
mode, case, arm, *args = sys.argv[1:]
if mode == "predict":
    sys.argv = ["cross_region_joint", "/input/panel.json", case, "/input/calibration.json", *args]
    if arm == "D":
        sys.argv.append("--joint")
    runpy.run_module("helixatlas_sphere.cross_region_joint", run_name="__main__", alter_sys=True)
elif mode == "score":
    from scripts.m1_4_joint_panel.worker import score
    score(case)
elif mode == "probe":
    import errno, json, os
    try:
        os.fork()
    except OSError as error:
        assert error.errno == errno.EPERM
    else:
        raise AssertionError("unexpected ability to fork")
    with open("/input/sentinel") as stream:
        assert stream.read() == "delegation-probe"
    try:
        open("/input/forbidden", "w")
    except OSError as error:
        assert error.errno == errno.EROFS
    else:
        raise AssertionError("input is writable")
    for path in ("/proc", "/sys", "/home", "/input/private", "/app/scripts/m1_4_joint_panel"):
        assert not os.path.exists(path), path
    print(json.dumps({"isolated": True, "root": sorted(os.listdir("/"))}))
else:
    raise AssertionError("unknown worker mode")
'''


def build(batch, commit):
    versions = prepare_runtime(batch / "runtime")
    for name, files in (("predict-app", PREDICT_FILES), ("score-app", SCORE_FILES)):
        root = batch / name
        root.mkdir()
        for relative in files:
            target = root / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(git("show", f"{commit}:{relative}"))
    path = Path(shutil.which("bwrap")).resolve(strict=True)
    with tempfile.TemporaryFile() as fd:
        _bpf(fd)
        policy = file_digest(fd, "sha256").hexdigest()
    return {"dependencies": versions, "bwrap": str(path), "bwrap_sha256": digest(path),
            "seccomp_sha256": policy, "memory_limit_bytes": MEMORY,
            "memory_metric": "cgroup v2 memory.peak (bytes)", "swap_limit_bytes": 0,
            "cache": "fresh anonymous worker, fresh scratch, no predictor warmup",
            "cpu": "serial, fixed CPU affinity, threads and forks denied by seccomp"}


def cgroup_parent():
    rows = Path("/proc/self/cgroup").read_text().splitlines()
    if len(rows) != 1 or not rows[0].startswith("0::/"):
        raise ValueError("require unified cgroup v2")
    parent = CGROUP / rows[0].split("::", 1)[1].lstrip("/")
    if parent.name == "helixatlas-172-supervisor":
        return parent.parent
    if "memory" not in (parent / "cgroup.controllers").read_text().split():
        raise ValueError("memory controller unavailable in the delegated cgroup")
    # systemd puts this process at the internal node initially. Move the supervisor
    # to a sibling leaf before enabling the no-internal-process memory controller.
    supervisor = parent / "helixatlas-172-supervisor"
    supervisor.mkdir()
    (supervisor / "cgroup.procs").write_text(str(os.getpid()))
    (parent / "cgroup.subtree_control").write_text("+memory")
    return parent


@contextmanager
def worker_cgroup(parent):
    path = parent / f"helixatlas-172-{uuid4().hex}"
    path.mkdir()
    try:
        (path / "memory.max").write_text(str(MEMORY))
        (path / "memory.swap.max").write_text("0")
        (path / "memory.oom.group").write_text("1")
        if (int((path / "memory.peak").read_text()) != 0 or
                int((path / "memory.max").read_text()) != MEMORY or
                int((path / "memory.swap.max").read_text()) != 0):
            raise ValueError("fresh memory.peak or memory limits unavailable")
        yield path
    finally:
        if (path / "cgroup.kill").exists():
            (path / "cgroup.kill").write_text("1")
        path.rmdir()


def _sync_output(stream):
    stream.flush()
    os.fsync(stream.fileno())


def _sync_dir(path):
    fd = os.open(path, os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def measure(out, runtime, app, bindings, environment, parent, mode, case, arm, seconds, expected=None):
    """Start measurement before checking input and include fully written worker JSON."""
    started = time.monotonic_ns()
    deadline = started + seconds * 10**9
    out.mkdir()
    row = dict(mode=mode, case=case, arm=arm, utc_started=utc(), status="worker_failed",
               wall_limit_seconds=seconds, memory_limit_bytes=MEMORY, memory_peak_bytes=None,
               exit_status=None, limit=None, error=None)
    write_json(out / "start.json", row)
    for name in RAW_STREAMS:
        (out / name).touch(exist_ok=False)
    cpu = min(os.sched_getaffinity(0))
    row["cpu"] = cpu
    try:
        for destination, path in bindings.items():
            if path.is_symlink() or not (path.is_file() or path.is_dir()):
                raise ValueError(f"missing or non-regular bind {destination}")
            if expected is not None and destination in expected and digest(path) != expected[destination]:
                raise ValueError(f"sealed input mismatch for {destination}")
        binary = Path(environment["bwrap"])
        if digest(binary) != environment["bwrap_sha256"]:
            raise ValueError("Bubblewrap differs from the frozen executable")
        with worker_cgroup(parent) as cgroup, tempfile.TemporaryFile() as policy, \
                (out / "stdout").open("r+b") as stdout, (out / "stderr").open("r+b") as stderr:
            row["cgroup"] = str(cgroup)
            _bpf(policy)
            if file_digest(policy, "sha256").hexdigest() != environment["seccomp_sha256"]:
                raise ValueError("seccomp policy differs from the frozen bytes")
            policy.seek(0)
            command = [str(binary), "--unshare-all", "--unshare-user", "--as-pid-1", "--disable-userns",
                       "--die-with-parent", "--cap-drop", "ALL", "--clearenv", "--add-seccomp-fd",
                       str(policy.fileno()), "--ro-bind", str(runtime), "/", "--ro-bind", str(app), "/app",
                       "--tmpfs", "/input", "--tmpfs", "/scratch", "--setenv", "NUMBA_CACHE_DIR", "/scratch",
                       "--chdir", "/input"]
            for key, value in THREAD_LIMITS.items():
                command += ["--setenv", key, value]
            for destination, path in bindings.items():
                command += ["--ro-bind", str(path), f"/input/{destination}"]
            command += ["--remount-ro", "/input", "--", "/python/bin/python3", "-I", "-S", "-B", "-c",
                        BOOT, mode, case, arm]
            if mode == "predict":
                command += ["--alpha", str(float(Fraction(CONTRACT["alpha"]))), "--max-window-assignments",
                            str(CONTRACT["max_window_assignments"])]

            def attach():
                # Move before exec so the Bubblewrap and Python descendants inherit the leaf.
                (cgroup / "cgroup.procs").write_text(str(os.getpid()))
                os.sched_setaffinity(0, {cpu})

            remaining = (deadline-time.monotonic_ns()) / 10**9
            if remaining > 0:
                child = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=stdout, stderr=stderr,
                                         env={}, pass_fds=(policy.fileno(),), preexec_fn=attach)
                try:
                    child.wait(timeout=max(0, (deadline-time.monotonic_ns()) / 10**9))
                except subprocess.TimeoutExpired:
                    (cgroup / "cgroup.kill").write_text("1")
                    child.wait()
                    row["limit"] = "wall_clock"
                row["exit_status"] = child.returncode
            else:
                row["limit"] = "wall_clock"
            row["memory_peak_bytes"] = int((cgroup / "memory.peak").read_text())
            row["memory_events_raw"] = events = (cgroup / "memory.events").read_text()
            if any(int(count) for name, count in map(str.split, events.splitlines())
                   if name in {"oom", "oom_kill", "oom_group_kill"}):
                row["limit"] = "cgroup_memory"
            _sync_output(stdout)
            _sync_output(stderr)
        _sync_dir(out)
        if row["exit_status"] == 0:
            try:
                if not isinstance(read_json(out / "stdout"), dict):
                    raise ValueError("worker JSON must be an object")
                row["status"] = "completed"
            except (ValueError, UnicodeError) as error:
                row["status"], row["error"] = "malformed_receipt", str(error)
        if row["exit_status"] != 0 and not row["limit"] and row["memory_peak_bytes"] == 0:
            row.update(status="preflight_failure", error="worker did not charge the dedicated cgroup")
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        row.update(status="preflight_failure", error=str(error))
    row["wall_ns"] = time.monotonic_ns() - started
    if row["wall_ns"] >= seconds * 10**9 and row["limit"] is None and row["status"] != "preflight_failure":
        row["limit"] = "wall_clock"
    if row["limit"]:
        row["status"] = "resource_unresolved"
    row.update(utc_finished=utc(), raw_sha256={name: digest(out / name) for name in RAW_STREAMS})
    data = (json.dumps(row, sort_keys=True, indent=2) + "\n").encode()
    with (out / "resource.json").open("xb") as resource:
        resource.write(data)
        _sync_output(resource)
    _sync_dir(out)
    return row, row["raw_sha256"] | {"resource.json": sha256(data).hexdigest()}


def probe(out, batch, environment, parent):
    """Test the actual namespace and dedicated cgroup before consuming an execution stage."""
    with tempfile.TemporaryDirectory(prefix="helixatlas-172-probe-") as directory:
        path = Path(directory) / "sentinel"
        path.write_text("delegation-probe")
        row, _ = measure(out, batch / "runtime", batch / "predict-app", {"sentinel": path}, environment,
                         parent, "probe", "", "", CONTRACT["prediction_seconds"])
        return row
