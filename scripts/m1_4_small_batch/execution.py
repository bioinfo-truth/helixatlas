"""Build the exact runtime allowlist and supervise fresh Bubblewrap workers."""

import ctypes
import errno
from hashlib import sha256
from importlib import metadata
import os
from pathlib import Path
import platform
import re
import resource
import shutil
import signal
import subprocess
import sys
import sysconfig
import tempfile
import time
import tomllib

from .protocol import MEMORY_BYTES, REPO, digest, git, utc, write_json

DISTRIBUTIONS = ("biopython", "numpy", "numba", "llvmlite", "scipy")
PREDICTOR_FILES = ("__init__.py", "codec.py", "errors.py", "fastq.py", "flow.py", "local_path_shape.py",
                   "repeat_loop.py", "replay.py", "sampling_capacity.py", "schema.py", "store.py")
THREAD_LIMITS = dict.fromkeys(("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
                               "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"), "1")
EXCLUDE = {"__pycache__", "site-packages", "test", "tests", "_tests", "benchmarks", "ensurepip", "idlelib"}
SUPERVISION = {
    "memory_bytes": MEMORY_BYTES, "memory_mechanism": "hard RLIMIT_AS bounds RSS above virtual allocations",
    "rss": "Linux wait4 ru_maxrss (KiB), maximum single-process high-water including reaped Bubblewrap child",
    "wall": "monotonic from before spawn through wait4, one fresh serial sandbox per case/arm",
    "cpu": "one CPU, single-process and single-thread enforced by kernel seccomp",
    "cache": "no persisted predictor/reference cache; report algorithm counters and zero explicit cache hits",
    "page_cache": "same full anonymous input read once before each timed launch; no predictor warmup",
    "namespace": "Bubblewrap all namespaces, private root, no proc/sys/home, read-only file mounts and fresh scratch tmpfs",
}
BOOT = '''
import os, runpy, signal, sys

def wall_limit(signum, frame):
    raise SystemExit(124)

signal.signal(signal.SIGALRM, wall_limit)
remaining = (int(sys.argv[1]) - __import__("time").monotonic_ns()) / 1e9
if remaining <= 0:
    raise SystemExit(124)
signal.setitimer(signal.ITIMER_REAL, remaining)
mode, case, capacity, *extra = sys.argv[2:]
sys.path[:0] = ["/app", "/python/dependencies"]
try:
    if mode == "probe":
        import errno, json, resource
        try:
            os.fork()
        except OSError as e:
            fork_blocked = e.errno == errno.EPERM
        else:
            raise AssertionError("fork should be denied")
        hidden = {name: os.path.exists(name) for name in extra}
        try:
            with open("/input/new", "w"):
                pass
        except OSError as e:
            readonly = e.errno == errno.EROFS
        else:
            readonly = False
        print(json.dumps({"root": sorted(os.listdir("/")), "inputs": sorted(os.listdir("/input")),
                          "hidden_paths_exist": hidden, "input_readonly": readonly, "fork_blocked": fork_blocked,
                          "worker_peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}))
    elif mode == "predict":
        sys.argv = ["local_path_shape", "/input/panel.json", case, "--sampling-capacity", capacity, *extra]
        runpy.run_module("helixatlas_sphere.local_path_shape", run_name="__main__", alter_sys=True)
    elif mode == "reference":
        import json
        from pathlib import Path
        from scripts.m1_4_small_batch.reference import evaluate
        json.dump(evaluate(Path("/input"), case, capacity), sys.stdout, sort_keys=True)
    else:
        raise AssertionError("unknown worker mode")
except MemoryError:
    raise SystemExit(125)
'''


def _copy(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source.resolve(strict=True), target)


def _eligible(path):
    return not set(path.parts).intersection(EXCLUDE) and path.suffix not in {".pyc", ".pyo", ".nbc", ".nbi"}


def prepare_runtime(root):
    """Copy only the interpreter, stdlib, locked packages and resolved link libraries."""
    if platform.system() != "Linux" or not shutil.which("bwrap") or not shutil.which("ldd"):
        raise ValueError("the frozen supervisor requires Linux, Bubblewrap and ldd")
    root.mkdir()
    (root / "app").mkdir()
    (root / "input").mkdir()
    (root / "scratch").mkdir()
    interpreter = Path(sys._base_executable).resolve(strict=True)
    exe = root / "python/bin/python3"
    _copy(interpreter, exe)
    libroot = root / f"python/lib/python{sys.version_info.major}.{sys.version_info.minor}"
    stdlib = Path(sysconfig.get_path("stdlib"))
    for path in stdlib.rglob("*"):
        relative = path.relative_to(stdlib)
        if path.is_file() and _eligible(relative):
            _copy(path, libroot / relative)
    soname = sysconfig.get_config_var("INSTSONAME")
    if soname:
        host_lib = Path(sysconfig.get_config_var("LIBDIR")) / soname
        if host_lib.is_file():
            _copy(host_lib, root / "python/lib" / soname)
    with (REPO / "uv.lock").open("rb") as stream:
        locked = {(p["name"], p["version"]) for p in tomllib.load(stream)["package"]}
    versions = {}
    for name in DISTRIBUTIONS:
        distribution = metadata.distribution(name)
        if (name, distribution.version) not in locked:
            raise ValueError(f"installed {name} differs from the locked version")
        versions[name] = distribution.version
        for recorded in distribution.files:
            relative = Path(recorded)
            if relative.is_absolute() or ".." in relative.parts or not _eligible(relative):
                continue
            path = distribution.locate_file(recorded)
            if path.is_file():
                _copy(path, root / "python/dependencies" / relative)
    # ldd reports absolute loader and system-library names. Wheel-relative and
    # CPython-relative objects are already in the allowlist at their relative layout.
    libraries = {exe} | set((root / "python").rglob("*.so*"))
    for binary in sorted(libraries):
        if not binary.is_file() or ".so" not in binary.name and binary != exe:
            continue
        result = subprocess.run(["ldd", str(binary)], capture_output=True, text=True, check=False,
                                env={"PATH": "/usr/bin:/bin", "LC_ALL": "C"})
        for value in re.findall(r"(?:=> )?(/[^\s]+) \(0x[\da-f]+\)", result.stdout):
            path = Path(value).resolve()
            if not path.is_relative_to(root) and not path.is_relative_to(interpreter.parent.parent):
                target = root / value.lstrip("/")
                if not target.exists():
                    _copy(path, target)
    return versions


def prepare_app(root, commit, *, reference=False):
    if reference:
        prefix = "scripts/m1_4_small_batch/"
        files = [prefix + name for name in ("__init__.py", "protocol.py", "reference.py")]
    else:
        files = ["helixatlas_sphere/" + name for name in PREDICTOR_FILES]
    root.mkdir()
    for name in files:
        target = root / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(git("show", f"{commit}:{name}"))


def host_environment(versions):
    bwrap = Path(shutil.which("bwrap")).resolve(strict=True)
    with tempfile.TemporaryFile() as policy:
        _bpf(policy)
        policy_sha256 = sha256(policy.read()).hexdigest()
    with Path("/proc/cpuinfo").open() as stream:
        cpu_model = sorted({line.split(":", 1)[1].strip() for line in stream if line.startswith("model name")})
    return {"kernel": platform.release(), "machine": platform.machine(), "cpu_model": cpu_model,
            "cpu": min(os.sched_getaffinity(0)), "python": sys.version, "dependencies": versions,
            "bwrap": str(bwrap), "bwrap_sha256": digest(bwrap), "seccomp_bpf_sha256": policy_sha256,
            "supervision": SUPERVISION}


def _bpf(output):
    """Compile a syscall policy before launching, then install it after namespace creation."""
    library = ctypes.CDLL("libseccomp.so.2", use_errno=True)
    library.seccomp_init.argtypes = [ctypes.c_uint32]
    library.seccomp_init.restype = ctypes.c_void_p
    library.seccomp_syscall_resolve_name.argtypes = [ctypes.c_char_p]
    library.seccomp_rule_add.argtypes = [ctypes.c_void_p, ctypes.c_uint32, ctypes.c_int, ctypes.c_uint]
    library.seccomp_export_bpf.argtypes = [ctypes.c_void_p, ctypes.c_int]
    library.seccomp_release.argtypes = [ctypes.c_void_p]
    context = library.seccomp_init(0x7fff0000)  # SCMP_ACT_ALLOW
    if not context:
        raise RuntimeError("failed to initialize the worker seccomp filter")
    try:
        for name in (b"clone", b"clone3", b"fork", b"vfork", b"unshare", b"setns"):
            number = library.seccomp_syscall_resolve_name(name)
            if number == -1:
                continue
            if library.seccomp_rule_add(context, 0x00050000 | errno.EPERM, number, 0):
                raise RuntimeError(f"cannot restrict syscall {name.decode()}")
        if library.seccomp_export_bpf(context, output.fileno()):
            raise RuntimeError("cannot export worker seccomp filter")
        output.seek(0)
    finally:
        library.seccomp_release(context)


def measure(directory, runtime, app, inputs, environment, mode, case, capacity, seconds, *, extra=()):
    directory.mkdir()
    # Read the identical whitelist once before the timing boundary for both arms.
    names = ("1.fq", "2.fq", f"{case}.json", "panel.json")
    for name in names:
        path = inputs / name
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"missing regular allowlisted file: {path}")
        path.read_bytes()
    started = utc()
    row = {"status": "not_started", "mode": mode, "case": case, "capacity": capacity, "utc_started": started,
           "wall_limit_seconds": seconds, "memory_limit_bytes": MEMORY_BYTES, "wall_ns": 0,
           "peak_rss_kib": None, "exit_status": None, "limit": None, "extra": list(extra)}
    write_json(directory / "start.json", row)

    def configure():
        resource.setrlimit(resource.RLIMIT_AS, (MEMORY_BYTES, MEMORY_BYTES))
        os.sched_setaffinity(0, {environment["cpu"]})

    with (directory / "stdout").open("xb") as stdout, (directory / "stderr").open("xb") as stderr, \
            tempfile.TemporaryFile() as policy:
        begin = None
        try:
            _bpf(policy)
            if sha256(policy.read()).hexdigest() != environment["seccomp_bpf_sha256"]:
                raise RuntimeError("worker seccomp policy differs from the frozen policy")
            policy.seek(0)
            command = [environment["bwrap"], "--unshare-all", "--unshare-user", "--as-pid-1", "--disable-userns",
                       "--die-with-parent", "--cap-drop", "ALL", "--clearenv", "--add-seccomp-fd",
                       str(policy.fileno()), "--ro-bind", str(runtime), "/", "--ro-bind", str(app), "/app",
                       "--tmpfs", "/input", "--tmpfs", "/scratch", "--setenv", "NUMBA_CACHE_DIR", "/scratch",
                       "--chdir", "/input"]
            for name in names:
                command += ["--ro-bind", str(inputs / name), f"/input/{name}"]
            command += ["--remount-ro", "/input"]
            for key, value in THREAD_LIMITS.items():
                command += ["--setenv", key, value]
            begin = time.monotonic_ns()
            deadline = begin + int(seconds * 10**9)
            command += ["--", "/python/bin/python3", "-I", "-S", "-B", "-c", BOOT,
                        str(deadline), mode, case, capacity, *extra]
            child = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=stdout, stderr=stderr,
                                     env={}, pass_fds=(policy.fileno(),), start_new_session=True,
                                     preexec_fn=configure)
        except (OSError, RuntimeError, subprocess.SubprocessError) as error:
            row["error"] = str(error)
        else:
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
                    break
                time.sleep(min(0.001, (deadline - now) / 10**9))
            child.returncode = os.waitstatus_to_exitcode(status)
            row.update(exit_status=child.returncode, peak_rss_kib=usage.ru_maxrss,
                       rss_complete=not killed and child.returncode >= 0,
                       user_cpu_seconds=usage.ru_utime, system_cpu_seconds=usage.ru_stime)
            limit = None
            if killed or now >= deadline or child.returncode == 124:
                limit = "wall_clock"
            elif child.returncode == 125 or b"Cannot allocate memory" in (directory / "stderr").read_bytes():
                limit = "address_space"
            elif usage.ru_maxrss * 1024 >= MEMORY_BYTES:
                limit = "rss"
            row.update(limit=limit, status="resource_unresolved" if limit else
                       ("completed" if child.returncode == 0 else "worker_failed"))
        if begin is not None:
            row["wall_ns"] = time.monotonic_ns() - begin
    row.update(utc_finished=utc(), stdout_sha256=digest(directory / "stdout"),
               stderr_sha256=digest(directory / "stderr"))
    write_json(directory / "resource.json", row)
    return row
