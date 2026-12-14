"""Linux cgroup v2 provider for m1_4_resource_guard. Requires exclusive delegation."""
from contextlib import contextmanager, ExitStack
import os
from pathlib import Path
import select
import shutil
import signal
import subprocess
import sys
import threading
import time
from uuid import uuid4


def counters(raw):
    result = {}
    for line in raw.splitlines():
        key, value = line.split()
        if key in result or not value.isdecimal():
            raise ValueError("malformed counter")
        result[key] = int(value)
    return result


# Only this trusted bootstrap runs before release. EOF never authorizes exec.
_GATE = """
import os, sys
if os.read(0, 1) != b'G':
    sys.exit(125)
os.close(int(sys.argv[1]))
os.dup2(os.open('/dev/null', os.O_RDONLY), 0)
os.execv(sys.argv[2], sys.argv[2:])
"""

# Independent of the worker leaf. A dead controller closes its sole writer.
_WATCH = """
import os, sys
if os.read(0, 1) != b'D':
    os.write(int(sys.argv[1]), b'1')
"""


class _Leaf:
    pending = False
    awaiting_exit = False

    def __init__(self, path, disk, stack):
        self.path = path
        self.disk = disk
        self.child = None
        self._claim = threading.Lock()
        self.fd = os.open(path, os.O_DIRECTORY | os.O_NOFOLLOW)
        stack.callback(os.close, self.fd)
        self.kill_fd = os.open("cgroup.kill", os.O_WRONLY, dir_fd=self.fd)
        stack.callback(os.close, self.kill_fd)
        self.event_fd = os.open("memory.events", os.O_RDONLY, dir_fd=self.fd)
        stack.callback(os.close, self.event_fd)
        self.poller = select.poll()
        self.poller.register(self.event_fd, select.POLLPRI)
        for key, value in (("memory.max", str(4 << 30)), ("memory.swap.max", "0"),
                           ("cpu.max", "200000 100000"), ("cgroup.max.depth", "0")):
            self._write(key, value)
            if self._read(key).strip() != value:
                raise RuntimeError(key)
        if self.populated() or int(self._read("memory.peak")):
            raise RuntimeError("expected fresh leaf")
        self.watch = subprocess.Popen(
            [sys.executable, "-ISB", "-c", _WATCH, str(self.kill_fd)],
            stdin=subprocess.PIPE, pass_fds=(self.kill_fd,), env={})

    def claim(self):
        if not self._claim.acquire(blocking=False):
            raise RuntimeError("leaf already claimed")

    def _read(self, name):
        with os.fdopen(os.open(name, os.O_RDONLY, dir_fd=self.fd)) as stream:
            return stream.read()

    def _write(self, name, value):
        with os.fdopen(os.open(name, os.O_WRONLY, dir_fd=self.fd), "w") as stream:
            stream.write(value)

    def _members(self):
        return set(map(int, self._read("cgroup.procs").split()))

    def check_identity(self, *, releasing=False):
        try:
            members = self._members()
            if (not os.path.samestat(os.fstat(self.fd), self.path.lstat())
                    or os.getpid() in members or self.watch.poll() is not None):
                raise RuntimeError("lost task identity or watchdog")
            if self.pending and (members != {self.child.pid} or
                                 (releasing and self.child.poll() is not None)):
                raise RuntimeError("lost gate identity")
        except BaseException:
            if self.pending:
                # EOF rejects even a gate that can no longer be found in the leaf.
                self._reject()
            raise

    def _reject(self):
        self.pending = False
        self.awaiting_exit = True
        self.child.stdin.close()
        try:
            self.child.wait(timeout=0.1)
        except subprocess.TimeoutExpired:
            return  # Keep checking this child independently of populated.
        self.awaiting_exit = False

    def events(self):
        return counters(os.pread(self.event_fd, 65536, 0).decode("ascii"))

    def populated(self):
        value = counters(self._read("cgroup.events"))["populated"]
        if value not in (0, 1):
            raise ValueError("bad populated")
        return bool(value) or (self.awaiting_exit and self.child.poll() is None)

    def metrics(self):
        def optional(fn):
            try:
                return fn()
            except (OSError, ValueError, IndexError):
                return None

        def rss():
            return os.sysconf("SC_PAGE_SIZE") * sum(
                int(Path(f"/proc/{pid}/statm").read_text().split()[1]) for pid in self._members())

        stats = optional(lambda: counters(self._read("memory.stat"))) or {}
        return dict(current=optional(lambda: int(self._read("memory.current"))),
                    peak=optional(lambda: int(self._read("memory.peak"))),
                    anon=stats.get("anon"), file=stats.get("file"), kernel=stats.get("kernel"),
                    rss=optional(rss), disk_free=optional(lambda: shutil.disk_usage(self.disk).free))

    def prepare(self, command):
        # Trusted operator supplies only this library's input/output and sandbox argv.
        source, output, *argv = command
        if not argv:
            raise ValueError("empty sandbox command")
        args = ["/usr/bin/bwrap", "--unshare-all", "--die-with-parent", "--new-session",
                "--cap-drop", "ALL", "--clearenv", "--proc", "/proc", "--dev", "/dev",
                "--ro-bind", "/usr", "/usr", "--symlink", "usr/lib", "/lib",
                "--symlink", "usr/lib64", "/lib64", "--ro-bind", source, "/in",
                "--bind", output, "/out", "--chdir", "/out", "--", *argv]

        def attach():
            self._write("cgroup.procs", str(os.getpid()))

        self.child = subprocess.Popen([sys.executable, "-ISB", "-c", _GATE, str(self.fd), *args],
                                      pass_fds=(self.fd,), preexec_fn=attach,
                                      stdin=subprocess.PIPE, env={})
        self.pending = True
        self.check_identity()

    def release(self):
        if not self.pending:
            raise RuntimeError("no pending gate")
        self.check_identity(releasing=True)
        self.pending = False
        with self.child.stdin as pipe:
            pipe.write(b"G")

    def result(self):
        return self.child.poll()

    def wait(self, ms):
        for _, flags in self.poller.poll(ms):
            if not flags & select.POLLPRI or flags & (select.POLLHUP | select.POLLNVAL):
                raise RuntimeError("lost event subscription")

    def pause(self, ms):
        time.sleep(ms / 1000)

    def terminate(self, expired, sent):
        if self.pending:
            self._reject()
        # Pin the snapshot, then recheck all pinned identities in one read.
        # The exclusive leaf forbids worker migration. New forks are covered by kill.
        with ExitStack() as stack:
            pinned = {}
            for pid in self._members():
                if expired():
                    return
                if pid <= 0 or pid == os.getpid():
                    raise RuntimeError("unsafe member")
                try:
                    fd = os.pidfd_open(pid)
                except ProcessLookupError:
                    continue
                stack.callback(os.close, fd)
                pinned[pid] = fd
            if not pinned or expired():
                return
            members = self._members()
            for pid, fd in pinned.items():
                if expired():
                    return
                if pid in members:
                    try:
                        signal.pidfd_send_signal(fd, signal.SIGTERM)
                    except ProcessLookupError:
                        continue
                    sent()

    def kill(self):
        os.write(self.kill_fd, b"1")

    def close(self):
        try:
            if self.populated():
                self.kill()
            if self.child:
                self.child.stdin.close()
                self.child.wait(timeout=1)
            if self.populated():
                raise RuntimeError("leaf not empty")
            self.watch.stdin.write(b"D")
        finally:
            self.watch.stdin.close()
            self.watch.wait(timeout=1)


@contextmanager
def delegated_leaf(parent, disk):
    """Single-threaded supervisor only. Never adopt an existing task group."""
    parent = Path(parent).resolve(strict=True)
    if threading.active_count() != 1 or Path("/sys/fs/cgroup") not in parent.parents:
        raise ValueError("require single thread and delegated subtree")
    path = parent / f"helixatlas-195-{uuid4().hex}"
    path.mkdir()
    with ExitStack() as stack:
        stack.callback(path.rmdir)
        leaf = _Leaf(path, disk, stack)
        stack.callback(leaf.close)
        yield leaf
