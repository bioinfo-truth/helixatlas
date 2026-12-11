"""Exercise a dedicated cgroup v2 leaf with a child and its grandchild."""

import os
from pathlib import Path
import subprocess
import sys
from uuid import uuid4


def main():
    membership = Path("/proc/self/cgroup").read_text().strip()
    parent = Path("/sys/fs/cgroup") / membership.split("::")[1].lstrip("/")
    print(f"uid={os.getuid()} parent={parent}", flush=True)
    subprocess.run(["findmnt", "-T", str(parent), "-o", "TARGET,FSTYPE,OPTIONS"], check=True)
    print("controllers:", (parent / "cgroup.controllers").read_text().strip(), flush=True)
    if "--delegated" in sys.argv:
        supervisor = parent / "supervisor"
        supervisor.mkdir()
        (supervisor / "cgroup.procs").write_text(str(os.getpid()))
        (parent / "cgroup.subtree_control").write_text("+memory")
    leaf = parent / f"helixatlas-172-probe-{uuid4().hex}"
    leaf.mkdir()
    try:
        (leaf / "memory.max").write_text(str(512 << 20))
        (leaf / "memory.swap.max").write_text("0")
        (leaf / "memory.oom.group").write_text("1")
        assert int((leaf / "memory.peak").read_text()) == 0
        worker = """
import os, pathlib, subprocess, sys
pathlib.Path(sys.argv[1], "cgroup.procs").write_text(str(os.getpid()))
allocation = bytearray(b"x") * (8 << 20)
print("worker membership:", pathlib.Path("/proc/self/cgroup").read_text().strip(), flush=True)
subprocess.run([sys.executable, "-c", 'from pathlib import Path; a=bytearray(b"y")*(16<<20); print("grandchild membership:", Path("/proc/self/cgroup").read_text().strip(), flush=True)'], check=True)
"""
        completed = subprocess.run([sys.executable, "-c", worker, str(leaf)], check=False)
        peak = int((leaf / "memory.peak").read_text())
        print(f"child={leaf}\nexit_status={completed.returncode}\nmemory.peak={peak}", flush=True)
        print("memory.events:\n" + (leaf / "memory.events").read_text(), end="")
        assert completed.returncode == 0 and (24 << 20) <= peak <= (512 << 20)
    finally:
        leaf.rmdir()


if __name__ == "__main__":
    main()
