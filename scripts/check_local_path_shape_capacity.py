"""Run one public M1.4 development case under the functional resource limits."""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

from helixatlas_sphere.sampling_capacity import SamplingCapacity

FIXTURE = Path(__file__).resolve().parents[1] / "tests/fixtures/local_path_shape"
PANEL = FIXTURE / "anonymous/panel.json"
GENERATION = FIXTURE / "scoring/generation.json"


def compare_capacities(case_id: str) -> dict:
    from helixatlas_sphere.local_path_shape import predict
    from scripts.local_path_shape_reference import score_panel

    results = {}
    for capacity in SamplingCapacity:
        predictions = {arm: predict(PANEL, case_id, arm == "D", sampling_capacity=capacity)
                       for arm in ("C", "D")}
        reference = score_panel(PANEL, GENERATION, {case_id: predictions},
                                sampling_capacity=capacity, case_id=case_id)
        results[capacity.value] = {"predictions": predictions, "reference": reference}
    return results


def main() -> None:
    from scripts.measure_local_path_shape import RSS_LIMIT_KIB, SINGLE_PROCESS, WALL_SECONDS, _measure, _write_json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("q17", "q29", "q43"))
    parser.add_argument("output", type=Path, help="fresh output directory for this case")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    stdout, stderr = args.output / "comparison.json", args.output / "worker.stderr"
    worker = SINGLE_PROCESS + """
import json
from scripts.check_local_path_shape_capacity import compare_capacities

json.dump(compare_capacities(sys.argv[1]), sys.stdout, separators=(",", ":"), sort_keys=True)
"""
    run = _measure([sys.executable, "-c", worker, args.case], stdout, stderr,
                   min(os.sched_getaffinity(0)))
    receipt = {"case": args.case, "exit_status": run["exit_status"], "limit": run["limit"],
               "wall_limit_seconds": WALL_SECONDS, "address_space_limit_bytes": RSS_LIMIT_KIB * 1024}
    if run["limit"]:
        receipt["status"] = "resource_unresolved"
    elif run["exit_status"]:
        receipt["status"] = "failed"
    else:
        body = stdout.read_bytes()
        results = json.loads(body)
        receipt["comparison_sha256"] = sha256(body).hexdigest()
        limits = sorted({row["limit"] for result in results.values()
                         for row in (*result["predictions"].values(),
                                     result["reference"]["cases"][args.case])
                         if row.get("status") == "resource_unresolved"})
        if limits:
            receipt.update(status="resource_unresolved", limit=limits[0])
        elif any(result["reference"].get("stop_promotion") for result in results.values()):
            receipt["status"] = "failed"
        else:
            receipt["status"] = "passed"
    _write_json(args.output / "receipt.json", receipt)
    print(json.dumps(receipt, sort_keys=True))
    if receipt["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
