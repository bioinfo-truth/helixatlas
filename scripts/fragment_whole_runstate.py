"""Atomic, content-checked checkpoints for whole-sample PE150 runs."""

import ast
from contextlib import contextmanager
import fcntl
import gzip
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
from threading import Event, Thread
from time import monotonic, sleep
from uuid import uuid4


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def encoded(value):
    return json.dumps(value, ensure_ascii=True, allow_nan=False, sort_keys=True, separators=(",", ":")).encode()


def fingerprint(value):
    return hashlib.sha256(encoded(value)).hexdigest()


def write_json(path, value):
    path = Path(path)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        try:
            tmp.write(encoded(value))
            tmp.write(b"\n")
            tmp.flush()
            os.fsync(tmp.fileno())
            os.replace(tmp.name, path)
        finally:
            Path(tmp.name).unlink(missing_ok=True)


def read_json(path):
    return json.loads(Path(path).read_bytes())


def scientific(value):
    """Drop elapsed clock measurements; retain resource outcomes and deterministic work."""
    if isinstance(value, dict):
        return {k: scientific(v) for k, v in value.items() if not k.endswith("_seconds")}
    if isinstance(value, (list, tuple)):
        return [scientific(v) for v in value]
    return value


def pack(path, value):
    with Path(path).open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=3, mtime=0) as f:
            f.write(encoded(value))


def unpack(path):
    with gzip.open(path, "rb") as stream:
        return json.load(stream)


@contextmanager
def locked(folder):
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / ".run.lock").open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"Another run already owns {folder}") from exc
        try:
            yield
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)


def source_receipt(*, extra_sources=()):
    """Bind the transitive local Python imports and native index implementation."""
    repo = Path(__file__).resolve().parents[1]
    pending = [repo / "scripts" / f"fragment_whole_{name}.py"
               for name in ("sample", "runstate", "index", "inference")]
    pending.extend(repo / source for source in extra_sources)
    seen = set()
    while pending:
        path = pending.pop()
        if path in seen:
            continue
        seen.add(path)
        tree = ast.parse(path.read_bytes(), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names = [n.name for n in node.names]
            elif isinstance(node, ast.ImportFrom):
                anchor = ".".join(path.relative_to(repo).parts[:-node.level]) if node.level else ""
                base = ".".join(filter(None, (anchor, node.module)))
                names = [base, *(".".join(filter(None, (base, n.name))) for n in node.names)]
            else:
                continue
            for name in names:
                if not name or "*" in name:
                    continue
                stem = repo.joinpath(*name.split("."))
                for dep in [stem.with_suffix(".py"), stem / "__init__.py"]:
                    if dep.is_file() and dep not in seen:
                        pending.append(dep)
    seen.update((repo / "scripts").glob("fragment_whole*.cpp"))
    seen.update((repo / "scripts").glob("fragment_whole*.cc"))
    versions = {pkg: importlib.metadata.version(pkg) for pkg in ("numpy", "biopython")}
    return {"python": sys.version, "dependencies": versions,
            "files": {str(p.relative_to(repo)): digest(p) for p in sorted(seen)}}


def checkpoint(path, identity):
    if not path.exists():
        return None
    receipt = read_json(path / "receipt.json")
    if receipt["identity"] != identity:
        raise ValueError(f"Checkpoint belongs to different inputs or code: {path}")
    for name, expected in receipt["artifacts"].items():
        if digest(path / name) != expected:
            raise ValueError(f"Corrupt checkpoint: {path / name}")
    return receipt


def rss_tree(pid):
    """Sample the whole worker process tree, including external adapter tools."""
    snapshot = subprocess.check_output(["ps", "-axo", "pid=,ppid=,rss="], text=True)
    children = {}
    usage = {}
    for line in snapshot.splitlines():
        child, parent, kb = map(int, line.split())
        children.setdefault(parent, []).append(child)
        usage[child] = kb * 1024
    pending = [pid]
    total = 0
    while pending:
        child = pending.pop()
        total += usage.get(child, 0)
        pending.extend(children.get(child, ()))
    return total


def stop_group(process):
    if process.poll() is None:
        try:
            os.killpg(process.pid, signal.SIGTERM)
            process.wait(timeout=3)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
        except ProcessLookupError:
            pass


def execute(folder, command, seconds, memory_bytes):
    """Record failed attempts separately. Only the coordinator commits a completed worker."""
    folder.mkdir(parents=True, exist_ok=True)
    attempt = folder / uuid4().hex
    attempt.mkdir()
    with (attempt / "worker.log").open("wb") as log:
        started = monotonic()
        env = dict(os.environ, PYTHONHASHSEED="0", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        process = subprocess.Popen([*command, str(attempt)], stdout=log, stderr=log,
                                   start_new_session=True, env=env)
        peak, limit = 0, None
        try:
            while process.poll() is None:
                check_run_budget()
                peak = max(peak, rss_tree(process.pid))
                if peak > memory_bytes:
                    limit = "worker_rss"
                elif monotonic() - started > seconds:
                    limit = "worker_wall"
                if limit:
                    stop_group(process)
                    break
                sleep(0.25)
        finally:
            stop_group(process)
        metrics = dict(wall_seconds=monotonic() - started, sampled_tree_peak_bytes=peak,
                       returncode=process.returncode, limit=limit)
        write_json(attempt / "execution.json", metrics)
        if process.returncode and limit is None:
            raise RuntimeError(f"Worker exited with {process.returncode}, see {attempt / 'worker.log'}")
        return attempt, metrics


class RunInterrupted(Exception):
    """An explicitly requested checkpoint boundary was reached."""


class BatchLimit(Exception):
    """A run-wide operational limit leaves all committed scientific units reusable."""


# The coordinator may dispatch two worker subprocesses from Python threads.
# Every dispatch observes the same sample-wide limit.

_interrupted = Event()
_interrupt_reason = None


class SampleBudget:
    def __init__(self, root, index_dir, duration, max_bytes, max_rss):
        self.root = root
        self.index_dir = index_dir
        self.duration = duration
        self.max_bytes = max_bytes
        self.max_rss = max_rss
        self.finished = Event()
        self.peak_disk = 0
        self.peak_rss = 0

    def disk_usage(self):
        paths = [self.root]
        if not self.index_dir.is_relative_to(self.root) and self.index_dir.parent.is_dir():
            name=self.index_dir.name
            paths.extend(p for p in self.index_dir.parent.iterdir() if p.name==name or
                         p.name.startswith((name+".", "."+name+"-", "."+name+".")))
        sizes=subprocess.run(["du","-sk",*map(str,paths)],capture_output=True,text=True,check=False)
        return sum(int(line.split("\t",1)[0])*1024 for line in sizes.stdout.splitlines() if line)

    def measure(self, check_disk):
        global _interrupt_reason
        self.peak_rss=max(self.peak_rss,rss_tree(os.getpid()))
        if check_disk:
            self.peak_disk=max(self.peak_disk,self.disk_usage())
        if self.previous_wall+monotonic()-self.start>self.duration:
            reason="sample_wall"
        elif self.peak_rss>self.max_rss:
            reason="sample_tree_rss"
        elif self.peak_disk>self.max_bytes:
            reason="sample_disk"
        else:
            return
        _interrupt_reason=reason
        _interrupted.set()

    def monitor(self):
        deadline=monotonic()
        while not self.finished.wait(1):
            now=monotonic()
            self.measure(now>=deadline)
            if now>=deadline:
                deadline=now+15

    def __enter__(self):
        global _interrupt_reason
        _interrupted.clear()
        _interrupt_reason=None
        previous = [read_json(p) for p in (self.root/"run-resources").glob("*.json")]
        self.previous_wall = 0 if any(r["exit"]=="complete" and not r["limit"] for r in previous) else sum(
            r["wall_seconds"] for r in previous)
        self.start=monotonic()
        self.measure(True)
        self.thread=Thread(target=self.monitor,daemon=True)
        self.thread.start()
        return self

    def __exit__(self, kind, value, traceback):
        self.finished.set()
        self.thread.join()
        self.measure(True)
        target=self.root/"run-resources"
        target.mkdir(exist_ok=True)
        write_json(target/(uuid4().hex+".json"),dict(wall_seconds=monotonic()-self.start,
                   sampled_process_tree_peak_rss_bytes=self.peak_rss,maximum_output_disk_bytes=self.peak_disk,
                   previous_active_seconds=self.previous_wall,sample_wall_budget_seconds=self.duration,sample_disk_budget_bytes=self.max_bytes,
                   sample_rss_budget_bytes=self.max_rss,limit=_interrupt_reason,
                   exit=kind.__name__ if kind else "complete"))
        if _interrupted.is_set() and kind is None:
            raise BatchLimit(_interrupt_reason)


def check_run_budget():
    if _interrupted.is_set():
        raise BatchLimit(_interrupt_reason)
