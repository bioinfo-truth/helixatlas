"""Independent score worker entry point, run after verification of the prediction seal."""

import json
from pathlib import Path
import sys

from scripts.m1_4_small_batch.protocol import read_json

from .scoring import score_case


def score(case):
    path = Path("/input")
    jobs = {}
    for arm in ("C", "D"):
        resource = read_json(path / f"{arm}.resource.json")
        prediction = None
        if resource["status"] == "completed":
            prediction = read_json(path / f"{arm}.stdout")
        jobs[arm] = resource, prediction
    try:
        result = score_case(path, case, path / "controls", path / "truth.json",
                            path / "calibration.json", path / "rates.json", jobs)
    except (ValueError, OSError, KeyError, TypeError, IndexError, AttributeError) as error:
        result = {"case": case, "audit_failure": f"{type(error).__name__}: {error}"}
    json.dump(result, sys.stdout, sort_keys=True, allow_nan=False)
    sys.stdout.write("\n")
