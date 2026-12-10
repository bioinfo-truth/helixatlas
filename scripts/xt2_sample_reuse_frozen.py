"""Strictly reverify the unchanged public #141 prediction and receipt archive."""

from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

from scripts.xt2_sample_run import ROOT

BASELINE = "ffa9a39d3e8c5281d9837929516f8f01731f7983"
PANEL = "benchmarks/xt2-sample-v1"
RUN = "results/xt2-sample-v1-run"
INDEX = "results/xt2_sample_public_sha256.json"
SCORE = "results/xt2_sample_independent_scores.json"
EXPECTED = "d6803f370ca05691b8c2b9580ed1539a95d1a207beb5780b959cc2c32d4b7756"


def stable_score(raw):
    score = json.loads(raw)
    del score["scoring_seconds"]
    for case in score["cases"]:
        del case["reference_and_stop_review_s"]
    return sha256((json.dumps(score, sort_keys=True, indent=2) + "\n").encode()).hexdigest()


def main():
    git = ["git", "--no-optional-locks", "-C", str(ROOT)]
    frozen = json.loads(subprocess.check_output([*git, "show", f"{BASELINE}:{PANEL}/freeze.json"]))
    index = json.loads(subprocess.check_output([*git, "show", f"{BASELINE}:{INDEX}"]))
    paths = set(frozen["sources"]) | set(index) | {PANEL, RUN, INDEX}
    git_dir = subprocess.check_output([*git, "rev-parse", "--absolute-git-dir"], text=True).strip()
    with TemporaryDirectory(prefix="xt2-145-frozen-", dir=ROOT / ".venv") as folder:
        snapshot = Path(folder)
        with (snapshot / "source.tar").open("w+b") as stream:
            subprocess.run([*git, "archive", BASELINE, "--", *sorted(paths)], stdout=stream, check=True)
            stream.seek(0)
            with tarfile.open(fileobj=stream) as archive:
                archive.extractall(snapshot, filter="data")
        for name, hashes in index.items():
            if sha256((ROOT / name).read_bytes()).hexdigest() != hashes["public_sha256"]:
                raise ValueError(f"public checksum mismatch: {name}")
        for directory in (PANEL, RUN):
            expected = sorted(path.relative_to(snapshot) for path in (snapshot / directory).rglob("*")
                              if not path.is_dir())
            actual = sorted(path.relative_to(ROOT) for path in (ROOT / directory).rglob("*")
                            if not path.is_dir() or path.is_symlink())
            if actual != expected:
                raise ValueError(f"public archive entries changed: {directory}")
            for path in actual:
                if (ROOT / path).is_symlink() or (ROOT / path).read_bytes() != (snapshot / path).read_bytes():
                    raise ValueError(f"public archive content changed: {path}")
        # Git is used read-only for the scorer's recorded-revision binding.
        env = dict(os.environ, GIT_DIR=git_dir, GIT_WORK_TREE=str(snapshot))
        python = [sys.executable, "-B", "-m"]
        subprocess.run([*python, "scripts.xt2_sample_run", "verify", PANEL],
                       cwd=snapshot, env=env, check=True)
        rescored = subprocess.check_output([*python, "scripts.xt2_sample_score", PANEL, RUN],
                                           cwd=snapshot, env=env)
        archived = stable_score((snapshot / SCORE).read_bytes())
        if stable_score(rescored) != archived or archived != EXPECTED:
            raise ValueError("strict rescore differs from the archived stable score")
    print(archived)


if __name__ == "__main__":
    main()
