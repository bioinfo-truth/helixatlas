"""Frozen constants and byte-level formats for the #163 small batch."""

from datetime import datetime, timezone
from hashlib import file_digest, sha256
import json
import os
from pathlib import Path
import re
import subprocess

BASELINE = "06f7399380a17bcd4021f81b4bfaa35f5565d6e3"
RULES = "7b767cf33251466faefc885d8f5c5387e2e3506c"
BRANCH = "antumi/90ec274b-review-structure-family-capacity"
VERSION = "helixatlas-163/v2"
TASK = "90ec274b-7d42-4819-ad45-0655f4785b2a"
REPO = Path(__file__).resolve().parents[2]
CODE = "scripts/m1_4_small_batch"
DOC = "docs/m1-4-small-batch.md"
GRAMMARS = ("single-island", "internal-rejoins", "repeated-occurrence")
CONDITIONS = ("G", "K", "R", "E")
READ = 150
K = 31
BOUNDS = (180, 500)
ATTEMPTS = 20
MAX_CANDIDATES = 64
MAX_FRAGMENTS = 128
PREDICTIONS = 24
REFERENCES = 12
PREDICTION_SECONDS = 15
REFERENCE_SECONDS = 30
MEMORY_BYTES = 1 << 30
BATCH_NS = 720 * 10**9
CASE_KEY = re.compile(r"a[0-9a-f]{24}")


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="microseconds").replace("+00:00", "Z")


def timestamp(value):
    if not isinstance(value, str) or not value.endswith("Z"):
        raise ValueError("expected an explicit UTC timestamp ending with Z")
    return datetime.fromisoformat(value[:-1] + "+00:00")


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, row):
    with path.open("x", encoding="utf-8") as output:
        json.dump(row, output, sort_keys=True, indent=2)
        output.write("\n")


def tree(directory):
    if not directory.is_dir() or directory.is_symlink():
        raise ValueError(f"expected a regular directory: {directory}")
    result = {}
    for path in sorted(directory.rglob("*")):
        if path.is_symlink() or not (path.is_dir() or path.is_file()):
            raise ValueError(f"unexpected file type: {path}")
        if path.is_file():
            result[path.relative_to(directory).as_posix()] = digest(path)
    return result


def git(*args):
    return subprocess.check_output(["git", "-C", str(REPO), *args])


def code_identity(commit=None, *, require_task_branch=False):
    commit = commit or git("rev-parse", "HEAD").decode().strip()
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        raise ValueError("require a full commit SHA")
    git("merge-base", "--is-ancestor", commit, "HEAD")
    git("merge-base", "--is-ancestor", BASELINE, commit)
    if require_task_branch and git("branch", "--show-current").decode().strip() != BRANCH:
        raise ValueError("use the original #163 task branch")
    code_paths = git("ls-tree", "-r", "--name-only", commit, "--", CODE, DOC, "uv.lock").decode().splitlines()
    # Reject untracked importable protocol files as well as modifications of tracked ones.
    package = REPO / CODE
    live = {path.relative_to(REPO).as_posix() for path in package.glob("*.py")}
    if live != {path for path in code_paths if path.startswith(CODE + "/")} or DOC not in code_paths:
        raise ValueError("the entire reviewed protocol must be committed")
    blobs = {path: sha256(git("show", f"{commit}:{path}")).hexdigest() for path in code_paths}
    if any(digest(REPO / path) != expected for path, expected in blobs.items()):
        raise ValueError("the live protocol differs from the committed version")
    return {"baseline": BASELINE, "preregistration": RULES, "commit": commit, "blobs": blobs,
            "protocol_version": VERSION}


def review_receipt(path, stage, subject, *, earliest):
    """Validate a locally transcribed, independently returned native result reference."""
    if path.is_symlink() or not path.is_file():
        raise ValueError("provide the regular file containing the native review receipt")
    row = read_json(path)
    fields = {"stage", "subject_sha256", "utc", "reviewer", "native_result_ref", "admitted"}
    if (set(row) != fields or row["stage"] != stage or row["subject_sha256"] != subject
            or row["admitted"] is not True
            or not all(isinstance(row[key], str) and row[key].strip() for key in ("reviewer", "native_result_ref"))
            or not timestamp(earliest) <= timestamp(row["utc"]) <= timestamp(utc())):
        raise ValueError(f"missing valid independent {stage} admission for {subject}")
    return row


def fresh_batch(batch):
    # Evidence remains outside the checkout and all of its import paths.
    if batch.resolve().is_relative_to(REPO):
        raise ValueError("use a separate evidence directory outside the task worktree")
    batch.mkdir(mode=0o700)


def _launch_root():
    common = Path(git("rev-parse", "--path-format=absolute", "--git-common-dir").decode().strip())
    return common / f"helixatlas-163-{TASK}"


def _sync_directory(directory):
    fd = os.open(directory, os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def claim_stage(batch, output, stage, freeze_sha256, admitted_sha256, receipt):
    """Consume an admitted stage once within the original task's host repository."""
    root = _launch_root()
    root.mkdir(mode=0o700, exist_ok=True)
    _sync_directory(root.parent)
    claim = root / f"{freeze_sha256}.{stage}"
    if output.exists():
        raise FileExistsError(f"stage output already exists: {output}")
    try:
        claim.mkdir(mode=0o700)
    except FileExistsError as error:
        raise ValueError(f"{stage} already claimed for {freeze_sha256}: {claim}") from error
    # The directory is the authority. Even an interrupted or missing metadata
    # write consumes the claim. Sync it before any worker can be started.
    _sync_directory(root)
    with (claim / "start.json").open("x", encoding="utf-8") as stream:
        json.dump({"stage": stage, "freeze_sha256": freeze_sha256, "admitted_sha256": admitted_sha256,
                   "native_result_ref": receipt["native_result_ref"], "batch": str(batch.resolve()),
                   "utc": utc(), "task": TASK}, stream, sort_keys=True, indent=2)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    _sync_directory(claim)
    return claim / "start.json"
