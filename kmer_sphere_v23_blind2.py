"""V23 SECOND blind-qualification runner (non-peeking pass).

Same engine as `kmer_sphere_v23.py`; the source contract is the second
genome-disjoint panel (which excludes the first blind panel).
"""

from __future__ import annotations

from pathlib import Path

import kmer_sphere_v23 as v23

v23.SOURCE_CONTRACT = Path("results/kmer_sphere_v23_blind2_source_contract.json")
v23.RESULT = Path("results/kmer_sphere_v23_blind2.json")
v23.ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"


def main() -> None:
    v23.main()


if __name__ == "__main__":
    main()
