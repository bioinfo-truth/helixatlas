"""Run the frozen V21h2 exact equivalent-offset/state compression replay."""

from __future__ import annotations

import json
from pathlib import Path

from kmer_sphere_v21h_plugin_merge_audit import run


CONTRACT = Path("results/kmer_sphere_v21h2_equivalent_state_compression_contract.json")
RESULT = Path("results/kmer_sphere_v21h2_equivalent_state_compression.json")


if __name__ == "__main__":
    payload = run(CONTRACT)
    payload["experiment"] = "v21h2_equivalent_offset_state_compression"
    payload["status"] = "completed_paired_development_replay"
    encoded = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    RESULT.write_text(encoded)
    print(encoded, end="")
