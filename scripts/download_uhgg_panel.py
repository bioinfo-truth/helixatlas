"""Download the UHGG v2 species-representative panel (direction (a): full gut set).

The Unified Human Gastrointestinal Genome (UHGG) v2.0 catalog clusters 289,232
prokaryotic gut genomes into 4,744 species representatives (Almeida et al. 2021,
Nat. Biotechnol.; release v2.0).  This script selects a quality-filtered,
phylum-stratified sample of N representatives and downloads their DNA FASTA.

Source: ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0

Selection (honest, deterministic):
  1. species representatives only (Genome == Species_rep);
  2. completeness >= MIN_COMPLETENESS and contamination <= MAX_CONTAMINATION;
  3. a valid GTDB lineage (p__... ; ... ; s__...);
  4. stratified by phylum (proportional to the catalog), round-robin by MGYG id
     within each phylum, so the sample spans the full gut diversity.

Files land in data/ncbi/production_f23_gut/ (external drive via symlink), plus a
manifest.json recording {genome_id, species, phylum, lineage, length_bp, file}.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

BASE = "https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0"
METADATA_URL = f"{BASE}/genomes-all_metadata.tsv"
FNA_TMPL = f"{BASE}/species_catalogue/{{parent}}/{{genome}}/genome/{{genome}}.fna"

REPO_ROOT = Path(__file__).resolve().parents[1]
METADATA_PATH = REPO_ROOT / "data" / "uhgg_v2_metadata.tsv"
OUT_DIR = REPO_ROOT / "data" / "ncbi" / "production_f23_gut"

MIN_COMPLETENESS = 90.0
MAX_CONTAMINATION = 5.0
DEFAULT_N = 300
WORKERS = 8
RETRIES = 3


def parse_lineage(lineage: str) -> tuple[str | None, str | None]:
    """Return (phylum, species) from a GTDB lineage string."""
    phylum = species = None
    for field in lineage.split(";"):
        f = field.strip()
        if f.startswith("p__"):
            phylum = f[3:]
        elif f.startswith("s__"):
            species = f[3:]
    return phylum, species


def load_metadata() -> list[dict]:
    if not METADATA_PATH.exists():
        raise SystemExit(f"metadata not found: {METADATA_PATH}")
    rows: list[dict] = []
    with METADATA_PATH.open() as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != len(header):
                continue
            rows.append(dict(zip(header, parts)))
    return rows


def select_reps(rows: list[dict], n: int) -> list[dict]:
    reps = []
    for r in rows:
        if r["Genome"] != r.get("Species_rep", ""):
            continue
        try:
            comp = float(r["Completeness"])
            cont = float(r["Contamination"])
        except (KeyError, ValueError):
            continue
        if comp < MIN_COMPLETENESS or cont > MAX_CONTAMINATION:
            continue
        phylum, species = parse_lineage(r.get("Lineage", ""))
        if phylum is None or species is None:
            continue
        reps.append(
            {
                "genome_id": r["Genome"],
                "species": species,
                "phylum": phylum,
                "lineage": r["Lineage"],
                "length_bp": int(float(r["Length"])),
                "completeness": comp,
                "contamination": cont,
            }
        )

    # Stratify by phylum: proportional allocation, round-robin within phylum.
    by_phylum: dict[str, list[dict]] = {}
    for r in reps:
        by_phylum.setdefault(r["phylum"], []).append(r)
    for lst in by_phylum.values():
        lst.sort(key=lambda r: r["genome_id"])

    phyla = sorted(by_phylum)
    total = len(reps)
    target = min(n, total)
    counts = {p: max(1, round(target * len(by_phylum[p]) / total)) for p in phyla}
    # Trim any overshoot (rounding) so the sum is exactly target.
    while sum(counts.values()) > target:
        p = max(phyla, key=lambda q: counts[q])
        counts[p] -= 1

    picked: list[dict] = []
    for p in phyla:
        picked.extend(by_phylum[p][: counts[p]])
    picked.sort(key=lambda r: r["genome_id"])
    return picked


def fna_url(genome_id: str) -> str:
    return FNA_TMPL.format(parent=genome_id[:11], genome=genome_id)


def fetch(url: str, dest: Path) -> None:
    for attempt in range(RETRIES):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "helixatlas/1.0"})
            with urllib.request.urlopen(req, timeout=120) as resp, dest.open("wb") as out:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    out.write(chunk)
            return
        except Exception as exc:  # noqa: BLE001
            if attempt == RETRIES - 1:
                raise
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"failed to fetch {url}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("-n", type=int, default=DEFAULT_N, help="target species count")
    ap.add_argument("--metadata", type=Path, default=METADATA_PATH)
    ap.add_argument("--out", type=Path, default=OUT_DIR)
    ap.add_argument("--fetch-metadata", action="store_true")
    args = ap.parse_args()

    if args.fetch_metadata or not args.metadata.exists():
        print(f"downloading metadata -> {args.metadata}", flush=True)
        args.metadata.parent.mkdir(parents=True, exist_ok=True)
        fetch(METADATA_URL, args.metadata)

    rows = load_metadata()
    reps = select_reps(rows, args.n)
    print(f"qualified species reps: {len(reps)} selected (of catalog)", flush=True)

    args.out.mkdir(parents=True, exist_ok=True)
    manifest_path = args.out / "manifest.json"

    def _download(r: dict) -> dict | None:
        dest = args.out / f"{r['genome_id']}.fna"
        if dest.exists() and dest.stat().st_size > 0:
            return {**r, "file": str(dest)}
        url = fna_url(r["genome_id"])
        try:
            fetch(url, dest)
        except Exception as exc:  # noqa: BLE001
            print(f"FAIL {r['genome_id']}: {exc}", flush=True)
            return None
        return {**r, "file": str(dest)}

    done = 0
    manifest = []
    with cf.ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futures = {ex.submit(_download, r): r for r in reps}
        for fut in cf.as_completed(futures):
            res = fut.result()
            if res is not None:
                manifest.append(res)
            done += 1
            if done % 25 == 0:
                print(f"  {done}/{len(reps)}", flush=True)

    manifest.sort(key=lambda r: r["genome_id"])
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"wrote {manifest_path} ({len(manifest)} genomes)", flush=True)
    return 0 if len(manifest) == len(reps) else 2


if __name__ == "__main__":
    sys.exit(main())
