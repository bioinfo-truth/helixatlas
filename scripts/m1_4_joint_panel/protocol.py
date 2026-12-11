"""Frozen constants and file-level receipts."""

from hashlib import sha256
import json
from pathlib import Path

from scripts.m1_4_small_batch.protocol import REPO, digest, git, read_json, tree

PACKAGE = "scripts/m1_4_joint_panel"
PREREGISTRATION = "4aa61c07903d883dff3b5d53cc51c99b300900aa"
CONTRACT_PATH = f"{PACKAGE}/contract.json"
CONTRACT = read_json(REPO / CONTRACT_PATH)
CAPACITY = "unlimited"
TARGET_CASES = CONTRACT["max_scores"]
CONDITIONS = CONTRACT["conditions"]
FAMILIES = tuple((grammar, replicate) for grammar in CONTRACT["grammars"]
                 for replicate in range(1, CONTRACT["families_per_grammar"] + 1))
EVIDENCE_SECTIONS = ("anonymous", "calibration", "private", "runtime", "predict-app", "score-app")
FROZEN_PATHS = (PACKAGE, "scripts/m1_4_small_batch", "helixatlas_sphere",
                "docs/m1-4-cross-region-joint.md", "docs/m1-4-joint-panel/contract.md",
                "uv.lock", "pyproject.toml")


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def object_digest(value):
    return sha256(canonical(value)).hexdigest()


def code_identity(commit):
    base = CONTRACT["baseline"]
    if len(commit) != 40 or any(c not in "abcdef0123456789" for c in commit):
        raise ValueError("expected a full commit SHA")
    git("merge-base", "--is-ancestor", base, PREREGISTRATION)
    git("merge-base", "--is-ancestor", PREREGISTRATION, commit)
    git("merge-base", "--is-ancestor", commit, "HEAD")
    paths = git("ls-tree", "-r", "--name-only", commit, "--", *FROZEN_PATHS).decode().splitlines()
    blobs = {path: sha256(git("show", f"{commit}:{path}")).hexdigest() for path in paths}
    if (blobs.get(CONTRACT_PATH) != sha256(git("show", f"{PREREGISTRATION}:{CONTRACT_PATH}")).hexdigest()
            or any(digest(REPO / path) != value for path, value in blobs.items())):
        raise ValueError("live code, contract or dependency lock differs from the fixed commit")
    for package in FROZEN_PATHS[:3]:
        if any(path.relative_to(REPO).as_posix() not in blobs
               for path in (REPO / package).rglob("*.py")):
            raise ValueError(f"untracked Python module in frozen package {package}")
    return {"commit": commit, "baseline": base, "preregistration": PREREGISTRATION, "files": blobs}


def file_inventory(batch):
    return {name: tree(batch / name) for name in EVIDENCE_SECTIONS}
