"""Read-only preprediction audit of the frozen material and certificates.

Run from the task worktree with the locked Python and pass the batch directory.
This command does not load predictor or formal scoring modules.
"""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path.cwd()))

from scripts.m1_4_joint_panel.__main__ import frozen
from scripts.m1_4_joint_panel.audit import _blocks, audit_certificate, audit_controls, audit_rates
from scripts.m1_4_joint_panel.protocol import CONTRACT, FAMILIES
from scripts.m1_4_small_batch.protocol import digest, read_json


def audit(batch):
    freeze, dispatch = frozen(batch)
    families = read_json(batch / "private/generation.json")["families"]
    if [(row["grammar"], row["replicate"]) for row in families] != list(FAMILIES):
        raise ValueError("family inventory differs from the preregistration")
    if sorted(case for row in families for case in row["cases"].values() if case) != dispatch:
        raise ValueError("family inventory does not match the anonymous schedule")
    rates = batch / "private/rates.json"
    factors = audit_rates(rates)
    certificates, coverage, control_count = 0, 0, 0
    occupied = set()
    for row in families:
        if row["status"] != "materialized":
            continue
        paired, geometry = {}, None
        for condition, case in row["cases"].items():
            directory = batch / "anonymous" / case
            spec = read_json(directory / f"{case}.json")
            certificate = read_json(batch / "calibration" / f"{case}.json")
            if geometry is None:
                control_dir = batch / "private/controls" / row["family"]
                geometry, controls = audit_controls(control_dir, spec)
                coverage += sum(len(control["molecules_by_start"]) for control in controls)
                control_count += len(controls)
                block_sets = [_blocks(spec["forks"])] + [
                    _blocks(read_json(control_dir / str(index) / "structure.json")["forks"])
                    for index in range(1, CONTRACT["controls_per_geometry"] + 1)
                ]
                for hashes in block_sets:
                    if occupied & hashes:
                        raise ValueError("complete sequence block duplicated across groups")
                    occupied.update(hashes)
            audit_certificate(certificate, rates, spec, geometry, "wide" if condition == "B" else "narrow")
            certificates += 1
            if condition in {"S+", "B"}:
                context_free = {key: value for key, value in spec.items() if key != "sampling_context"}
                paired[condition] = context_free, digest(directory / "1.fq"), digest(directory / "2.fq")
        if paired["S+"] != paired["B"]:
            raise ValueError("B and S+ do not have byte-identical FASTQ and shared geometry")
    return {
        "freeze_sha256": digest(batch / "freeze.json"), "execution_commit": freeze["source"]["commit"],
        "families": len(families), "family_statuses": dict(Counter(row["status"] for row in families)),
        "planned_cases": freeze["planned_cases"], "materialized_cases": len(dispatch),
        "case_certificates_checked": certificates, "control_structures": control_count,
        "control_start_coverages": coverage, "rate_inventory_rows": len(read_json(rates)),
        "factor_by_context": {key: str(value) for key, value in factors.items()},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", type=Path)
    print(json.dumps(audit(parser.parse_args().batch.resolve()), indent=2, sort_keys=True))
