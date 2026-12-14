"""Test whether local read geometry provides witnesses for candidate paths."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import hashlib
from itertools import combinations
import json

import numpy as np

from helixatlas_path.fragment_local import SymbolicBridge
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.multiview_fragment_context import neighbor_lists, sequence_verifiers, view_rankings
from scripts.read_neighbor_stability import ALPHABET
from scripts.read_overlap_comparison import KMER, LENGTH, MIN_OVERLAP


SEEDS = tuple(range(6701, 6725))
MODES = ("branch", "single_source_error", "gap", "branch_substitution")
VIEWS = ("ordered", "composition", "window", "multiview", "scrambled")
INTERVAL = (105, 217)
MAX_LAYOUT_STATES = 50_000


@dataclass(frozen=True, order=True)
class Observation:
    molecule_id: int
    read: str


@dataclass(frozen=True, order=True)
class Witness:
    first_molecule: int
    first_offset: int
    next_molecule: int
    next_offset: int

    @property
    def molecules(self):
        return frozenset((self.first_molecule, self.next_molecule))


def make_case(seed, mode):
    rng = np.random.default_rng(seed)
    base = rng.integers(4, size=460)
    alternate = base.copy()
    positions = [126, 134, 174, 182]
    alternate[positions] = (alternate[positions] + rng.integers(1, 4, size=len(positions))) % 4
    early_offsets = rng.integers(44, 58, size=(2, 7))
    tail_offsets = rng.integers(155, 165, size=(2, 7))
    gap_offsets = rng.integers(212, 222, size=(2, 7))
    shadow_offsets = rng.integers(0, 15, size=10)
    background = rng.integers(4, size=(12, LENGTH))

    def spell(values):
        return "".join(ALPHABET[values])

    pair = PairObservation("seed", spell(base[:LENGTH]), reverse_complement(spell(base[300:450])))
    sequences = [base[start:start + LENGTH].copy() for start in shadow_offsets]
    error_row = len(sequences) + 7
    for allele in (0, 1):
        template = alternate if allele and mode != "single_source_error" else base
        for start in early_offsets[allele]:
            piece = template[start:start + LENGTH].copy()
            if mode == "single_source_error" and len(sequences) == error_row:
                local = np.array(positions[:2]) - start
                piece[local] = alternate[positions[:2]]
            sequences.append(piece)
    for allele in (0, 1):
        template = alternate if allele and mode != "single_source_error" else base
        starts = gap_offsets[allele] if mode == "gap" else tail_offsets[allele]
        sequences.extend(template[start:start + LENGTH].copy() for start in starts)
    sequences.extend(background)

    matrix = np.asarray(sequences)
    if mode == "branch_substitution":
        errors = np.random.default_rng(seed + 30_000)
        matrix = (matrix + (errors.random(matrix.shape) < 0.005) * errors.integers(1, 4, size=matrix.shape)) % 4
    order = rng.permutation(len(matrix))
    observations = [Observation(int(molecule), spell(matrix[i])) for i, molecule in enumerate(order)]
    if mode == "single_source_error":
        observations.append(observations[error_row])  # Intentional replay of the same molecule.
    left, right = INTERVAL
    truth = {"seed_path": spell(base[left:right])}
    if mode != "single_source_error":
        truth["alternate_path"] = spell(alternate[left:right])
    return pair, observations, truth


def canonical_observations(observations):
    canonical = {}
    for row in observations:
        previous = canonical.setdefault(row.molecule_id, row)
        if previous != row:
            raise ValueError("a molecule has conflicting raw sequences")
    return tuple(canonical[key] for key in sorted(canonical))


def scramble(neighbors, seed):
    rng = np.random.default_rng(seed + 90_000)
    perm = np.r_[0, rng.permutation(np.arange(1, len(neighbors)))]
    rows = [[] for _ in neighbors]
    for i, targets in enumerate(neighbors):
        rows[int(perm[i])] = [int(perm[j]) for j in targets]
    return rows


def grow(seq, rows, verify, molecules, state_limit=MAX_LAYOUT_STATES):
    left, right = INTERVAL
    adjacent = [set() for _ in rows]
    for source, targets in enumerate(rows):
        for target in targets:
            adjacent[source].add(target)
            adjacent[target].add(source)

    candidates = defaultdict(set)
    geo_chains = sum(len(adjacent[mid] - {0}) for mid in adjacent[0])
    usable_chains = set()
    visited = 0
    for mid in sorted(adjacent[0]):
        for first_start in sorted(verify(0, mid)):
            first_end = first_start + LENGTH
            if not first_start <= left < first_end < right:
                continue
            for end in sorted(adjacent[mid] - {0}):
                if molecules[mid] == molecules[end]:
                    continue
                for relative in sorted(verify(mid, end)):
                    visited += 1
                    if visited > state_limit:
                        return {}, {"geometry_chains": geo_chains, "layout_states": visited,
                                    "status": "resource_unresolved"}
                    next_start = first_start + relative
                    next_end = next_start + LENGTH
                    if not left < next_start <= first_end - MIN_OVERLAP or next_end < right:
                        continue
                    overlap = first_end - next_start
                    if seq[mid][-overlap:] != seq[end][:overlap]:
                        continue
                    joined = seq[mid][left - first_start:] + seq[end][overlap:right - next_start]
                    assert len(joined) == right - left
                    usable_chains.add((mid, end))
                    candidates[joined].add(Witness(molecules[mid], first_start, molecules[end], next_start))
    return candidates, {"geometry_chains": geo_chains, "layout_states": visited,
                        "witnessed_chains": len(usable_chains),
                        "status": "paths_observed" if candidates else "coverage_unresolved"}


def two_independent(witnesses):
    return next(((left, right) for left, right in combinations(sorted(witnesses), 2)
                 if left.molecules.isdisjoint(right.molecules)), ())


def case_result(seed, mode):
    pair, raw, truth = make_case(seed, mode)
    observations = canonical_observations(raw)
    sequences = [pair.r1, *(row.read for row in observations)]
    ids = [-1, *(row.molecule_id for row in observations)]
    bridge = SymbolicBridge(pair.r1[-KMER:], reverse_complement(pair.r2)[:KMER])
    ranks, _ = view_rankings(sequences)
    lists = neighbor_lists(ranks)
    lists["scrambled"] = scramble(lists["multiview"], seed)
    verify = sequence_verifiers(sequences)
    output = {}
    for view in VIEWS:
        candidates, diagnostics = grow(sequences, lists[view], verify, ids)
        replicated = {path: parents for path, rows in candidates.items() if (parents := two_independent(rows))}
        reported = {}
        for kind, path in truth.items():
            witness = candidates.get(path, ())
            independent = replicated.get(path, ())
            reported[kind] = {"proposed": bool(witness), "replicated": bool(independent),
                              "witness_count": len(witness), "independent_witnesses": [
                                  [row.first_molecule, row.first_offset, row.next_molecule, row.next_offset]
                                  for row in independent]}
        output[view] = {**diagnostics, "expected_paths": reported,
                        "distinct_proposals": len(candidates),
                        "other_proposals": len(set(candidates) - set(truth.values())),
                        "replicated_other_paths": len(set(replicated) - set(truth.values())),
                        "unreplicated_proposals": len(candidates) - len(replicated),
                        "alternate_digest": hashlib.sha256(truth["alternate_path"].encode()).hexdigest()
                        if "alternate_path" in truth else None}
    return {"views": output, "unique_molecules": len(observations),
            "duplicate_observations": len(raw) - len(observations), "seed_bridge": bridge.sequence}


def run():
    panels = {str(seed): {mode: case_result(seed, mode) for mode in MODES} for seed in SEEDS}
    totals = {}
    for mode in MODES:
        totals[mode] = {}
        for view in VIEWS:
            rows = [panel[mode]["views"][view] for panel in panels.values()]
            totals[mode][view] = {
                "seed_path_replicated": sum(row["expected_paths"]["seed_path"]["replicated"] for row in rows),
                "alternate_proposed": sum(row["expected_paths"].get("alternate_path", {}).get("proposed", False) for row in rows),
                "alternate_replicated": sum(row["expected_paths"].get("alternate_path", {}).get("replicated", False) for row in rows),
                "panels_with_other_proposals": sum(row["other_proposals"] > 0 for row in rows),
                "panels_with_replicated_other_paths": sum(row["replicated_other_paths"] > 0 for row in rows),
                "coverage_unresolved": sum(row["status"] == "coverage_unresolved" for row in rows),
                "resource_unresolved": sum(row["status"] == "resource_unresolved" for row in rows),
                "mean_geometric_chains": float(np.mean([row["geometry_chains"] for row in rows])),
                "mean_witnessed_chains": float(np.mean([row.get("witnessed_chains", 0) for row in rows])),
            }
    primary = totals["branch"]
    return {"seeds": SEEDS, "seed_relative_interval": INTERVAL, "min_observed_overlap": MIN_OVERLAP,
            "max_layout_states": MAX_LAYOUT_STATES, "totals": totals, "panels": panels,
            "multiview_criterion_met": (primary["multiview"]["alternate_replicated"] >
                                        max(primary[view]["alternate_replicated"] for view in ("ordered", "scrambled"))),
            "negative_controls_passed": all(totals["single_source_error"][view]["panels_with_replicated_other_paths"] == 0
                                            and totals["gap"][view]["coverage_unresolved"] == len(SEEDS) for view in VIEWS)}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
