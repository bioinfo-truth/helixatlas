"""V23 blind-qualification runner: the V23 engine on the genome-disjoint panel.

Same gates and mechanisms as `kmer_sphere_v23.py`; only the source contract and
the result path differ.  The panel is frozen in the source contract before this
runner is invoked.
"""

from __future__ import annotations

from pathlib import Path

import kmer_sphere_v23 as v23

v23.SOURCE_CONTRACT = Path("results/kmer_sphere_v23_blind_source_contract.json")
v23.RESULT = Path("results/kmer_sphere_v23_blind.json")
v23.ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"


def main() -> None:
    v23.main()


if __name__ == "__main__":
    main()
