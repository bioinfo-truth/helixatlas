"""Run the frozen V21f6i exact vectorized witness calibration."""

from __future__ import annotations

import json
from pathlib import Path

from kmer_sphere_v21f6h_implicit_witness import run


CONTRACT = Path("results/kmer_sphere_v21f6i_vectorized_witness_contract.json")
RESULT = Path("results/kmer_sphere_v21f6i_vectorized_witness.json")


if __name__ == "__main__":
    payload = run(CONTRACT)
    encoded = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    RESULT.write_text(encoded)
    print(encoded, end="")
