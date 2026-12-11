"""Prediction-independent admission, independent controls and anonymous materialization."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from secrets import token_bytes

from helixatlas_sphere.cross_region_joint import assay_scope
from scripts.m1_4_small_batch.generation import (
    Reject, _fastq, _fixture, _internal_witnesses, _island, _mates, _private_stream,
    _starts, mother, reverse_complement, stream,
)
from scripts.m1_4_small_batch.protocol import BOUNDS, K, READ, digest, write_json
from scripts.m1_4_small_batch.reference import candidate_matrix

from .protocol import CONDITIONS, CONTRACT, FAMILIES, object_digest
from .rates import control_counts, integer_counts, inventory, normalise, rates


def block_hashes(forks):
    blocks = [forks[key] for key in ("prefix", "middle", "suffix")] + sum(forks["branches"], [])
    return {sha256(min(text, reverse_complement(text)).encode()).hexdigest() for text in blocks}


def historical_blocks():
    result = set()
    for domain in ("registered-public-small-batch", "issue-169-public-development-v1",
                   "development-probe-v1"):
        for grammar in CONTRACT["grammars"]:
            for attempt in range(1, CONTRACT["attempts"] + 1):
                try:
                    forks, _, _, _ = mother(domain, grammar, attempt)
                except Reject:
                    continue
                result.update(block_hashes(forks))
    return result


def check_literals(phases, grid):
    """Check every possible cell and grid row before making random draws."""
    allowed = list(map(set, zip(*grid.values(), strict=True)))
    for path in phases:
        for starts in grid.values():
            for mate, base in enumerate(starts):
                word = path[base:base + READ]
                coords = set().union(*(_starts(row, word) for row in phases))
                if coords & allowed[mate] != {base}:
                    raise Reject("mate does not map uniquely to its registered coordinate")


def _paths(forks):
    return [forks["prefix"] + left + forks["middle"] + right + forks["suffix"]
            for left, right in product(*forks["branches"])]


def _control_forks(rng, geometry):
    """Regenerate all letters from geometry alone, preserving repeat and rejoin positions."""
    fixed = {key: rng.sequence(size) for key, size in geometry["lengths"].items()}
    branches = []
    for parts in geometry["island_parts"]:
        first = _island(rng, parts[0])
        if len(parts) == 1:
            branches.append(sorted(first))
        else:
            join = rng.sequence(parts[1])
            last = _island(rng, parts[2])
            branches.append(sorted(a + join + b for a, b in zip(first, last, strict=True)))
    repeats = geometry["repeat_intervals"]
    if repeats:
        offsets = [region[0] - end for region, (_, end) in
                   zip(repeats, geometry["regions"], strict=True)]
        size = repeats[0][1] - repeats[0][0]
        repeated = rng.sequence(size)
        for key, start in zip(("middle", "suffix"), offsets, strict=True):
            seq = fixed[key]
            fixed[key] = seq[:start] + repeated + seq[start + size:]
        for delta in (-1, size):
            if fixed["middle"][offsets[0] + delta] == fixed["suffix"][offsets[1] + delta]:
                raise Reject("control repeat lacks distinct flanks")
    return fixed | {"branches": branches}


def geometry_of(forks, structure):
    return {key: structure[key] for key in ("regions", "repeat_intervals", "island_parts", "named_grid")} | {
        "lengths": {key: len(forks[key]) for key in ("prefix", "middle", "suffix")},
    }


def controls(domain, grammar, replicate, attempt, geometry, occupied):
    results = []
    grid = geometry["named_grid"]
    for index in range(1, CONTRACT["controls_per_geometry"] + 1):
        attempts = []
        control_domain = f"{domain}/control/{replicate}/{index}"
        for number in range(1, CONTRACT["control_attempts"] + 1):
            rng = stream(control_domain, grammar, attempt * 100 + number, "letters")
            try:
                forks = _control_forks(rng, geometry)
                phases = _paths(forks)
                check_literals(phases, grid)
                hashes = block_hashes(forks)
                if hashes & occupied or len(hashes) != 7:
                    raise Reject("control block repeats a target, historical or control block")
                for low, high in geometry["repeat_intervals"]:
                    word = phases[0][low:low + K]
                    if high - low < K or any(_starts(path, word) !=
                            {row[0] for row in geometry["repeat_intervals"]} for path in phases):
                        raise Reject("control repeat anchor changed occurrence inventory")
            except Reject as error:
                attempts.append(str(error))
                continue
            occupied.update(hashes)
            results.append(dict(index=index, domain=control_domain, attempt=number, rejected=attempts,
                                forks=forks, block_sha256=sorted(hashes)))
            break
        else:
            return results, {"control": index, "rejected": attempts}
    return results, None


def write_controls(directory, geometry, setups):
    directory.mkdir()
    write_json(directory / "geometry.json", geometry)
    for setup in setups:
        target = directory / str(setup["index"])
        target.mkdir()
        write_json(target / "structure.json", setup | {"cell_copies": [1, 1, 1, 1]})
        phases = _paths(setup["forks"])
        for start, coordinates in geometry["named_grid"].items():
            records, origins = [], {}
            for design, counts in control_counts().items():
                for phase, count in enumerate(counts):
                    for _ in range(count):
                        fragment = f"f{len(records):024x}"
                        records.append((fragment, _mates(phases[phase], *coordinates)))
                        origins[fragment] = {"phase": phase, "design": design}
            if len(records) > CONTRACT["max_control_molecules_per_start"]:
                raise ValueError("control exceeds its per-start limit")
            for mate in (0, 1):
                (target / f"{start}.{mate + 1}.fq").write_bytes(_fastq(records, mate))
            write_json(target / f"{start}.json", origins)


def sampled_rows(domain, grammar, replicate, attempt, condition):
    x, = CONTRACT["origin_x"][condition]
    totals, draws = {}, []
    for i, name in enumerate(CONTRACT["start_layers"]):
        interaction = CONTRACT["interactions"][CONTRACT["s_interactions"][condition][i]]
        weights = rates(CONTRACT["row_weights"][i], CONTRACT["column_weights"][i], interaction)
        weighted = [value * n for value, n in zip(weights, [x, 3 - x, 3 - x, x], strict=True)]
        masses = integer_counts(weighted)
        cutoffs = [sum(masses[:end]) for end in range(1, 5)]
        rng = stream(f"{domain}/count/{replicate}", grammar, attempt, f"{condition}/{name}")
        cells = [sum(value >= cutoff for cutoff in cutoffs)
                 for value in (rng.below(cutoffs[-1]) for _ in range(CONTRACT["molecules_per_s_layer"]))]
        draws.extend((name, phase) for phase in cells)
        counts = Counter(cells)
        totals[name] = {"counts": [counts[phase] for phase in range(4)],
                        "probabilities": list(map(str, normalise(weighted)))}
    return [("left", 0)] + draws, totals


def _sample_fixture(domain, grammar, attempt, key, condition, forks, grid, phases, rows, samples):
    shared = "S+" if condition == "B" else condition
    case = _private_stream(key, domain, grammar, attempt, "case-" + condition).token("a")
    labels = _private_stream(key, domain, grammar, attempt, "molecules-" + shared)
    ids = [labels.token("f") for _ in rows]
    if len(set(ids)) != len(ids):
        raise ValueError("anonymous molecule ID collision")
    layouts = [(fragment, phase, grid[name]) for fragment, (name, phase) in zip(ids, rows, strict=True)]
    ordered = layouts.copy()
    _private_stream(key, domain, grammar, attempt, "order-" + shared).shuffle(ordered)
    reads = [(fragment, _mates(phases[phase], *starts)) for fragment, phase, starts in ordered]
    order = [row[0] for row in ordered]
    origins = {fragment: {"phase": phase, "starts": starts, "copy": 0} for fragment, phase, starts in layouts}
    return {"case": case, "condition": condition, "spec": {
        "r1": "1.fq", "r2": "2.fq", "forks": forks | {"marginal_copies": 3},
        "seed_fragment_id": ids[0], "assay_starts": sorted(grid.values()),
        "fragments": {fragment: {"orientation": "FR", "library_span_bp": list(BOUNDS), "observed_span_bp": None}
                      for fragment in ids}},
        "fastq": [_fastq(reads, mate) for mate in (0, 1)],
        "hidden": [dict(x=x, order=order, origins=origins) for x in CONTRACT["origin_x"][condition]],
        "sampled": samples,
    }


def _materialize_case(batch, fixture, family, geometry, rate_digest):
    case, condition, spec = (fixture[key] for key in ("case", "condition", "spec"))
    context = "wide" if condition == "B" else "narrow"
    spec["sampling_context"] = f"issue-172-rates/{context}"
    directory = batch / "anonymous" / case
    directory.mkdir()
    write_json(directory / "panel.json", {"k": K, "mate_length": READ,
                                         "max_candidates": CONTRACT["max_candidates"], "cases": [case]})
    write_json(directory / f"{case}.json", spec)
    for name, contents in zip(("1.fq", "2.fq"), fixture["fastq"], strict=True):
        (directory / name).write_bytes(contents)
    write_json(batch / "calibration" / f"{case}.json", {
        "schema": "helixatlas-cross-region-calibration-v1", "source": f"rates.json#{context}",
        "source_sha256": rate_digest, "scope_sha256": assay_scope(spec, K),
        "independent_molecules_and_starts": True,
        "start_bounds": [{"starts": geometry["named_grid"][key],
                          "max_interaction_odds_factor": float(Fraction(CONTRACT["calibration_bounds"][context]))}
                         for key in CONTRACT["start_layers"]],
    })
    _, candidates = candidate_matrix(spec)
    directory = batch / "private" / "cases"
    write_json(directory / f"{case}.json", {
        "case": case, "family": family, "condition": condition, "control_context": context,
        "construction": fixture["hidden"], "sampled": fixture.get("sampled"),
        "junction_witnesses": fixture.get("junction_witnesses"),
        "catalog": {key: x for key, (x, _) in candidates.items()},
    })


def generate(batch, *, domain=CONTRACT["structure_domain"], key=None):
    key = token_bytes(32) if key is None else key
    if len(key) != 32:
        raise ValueError("anonymous key must have 32 bytes")
    for name in ("anonymous", "calibration", "private", "private/cases", "private/controls"):
        (batch / name).mkdir(mode=0o700)
    write_json(batch / "private" / "anonymity.json", {"domain": domain, "key_hex": key.hex()})
    rate_path = batch / "private" / "rates.json"
    write_json(rate_path, inventory())
    rate_digest = digest(rate_path)
    occupied, coordinates = historical_blocks(), set()
    ledger, dispatch = [], {}
    stop = False
    for grammar, replicate in FAMILIES:
        family = f"{grammar}-{replicate}"
        row = dict(family=family, grammar=grammar, replicate=replicate, attempts=[],
                   status="not_started_after_shortfall" if stop else "family_shortfall",
                   cases=dict.fromkeys(CONDITIONS))
        ledger.append(row)
        if stop:
            continue
        target_domain = f"{domain}/target/{replicate}"
        for attempt in range(1, CONTRACT["attempts"] + 1):
            try:
                forks, grid, phases, structure = mother(target_domain, grammar, attempt)
                check_literals(phases, grid)
                geometry = geometry_of(forks, structure)
                hashes = block_hashes(forks)
                signature = object_digest(geometry)
                if len(hashes) != 7 or hashes & occupied or signature in coordinates:
                    raise Reject("structure or complete block duplicates an admitted or historical mother")
                fixed = {
                    condition: _fixture(target_domain, grammar, attempt, condition, forks, grid, phases,
                                        structure, bytes(32)) for condition in ("E", "G")
                }
                if grammar == "internal-rejoins":
                    witness = [(f"cell{phase}", _mates(path, *grid["cross-a"]))
                               for phase, path in enumerate(phases)]
                    origins = {f"cell{phase}": {"starts": grid["cross-a"]} for phase in range(4)}
                    _internal_witnesses(witness, origins, phases, structure)
            except Reject as error:
                row["attempts"].append({"attempt": attempt, "rejected": str(error)})
                continue
            row.update(geometry_sha256=signature, block_sha256=sorted(hashes), accepted_attempt=attempt)
            row["attempts"].append({"attempt": attempt, "accepted": True})
            occupied.update(hashes)
            coordinates.add(signature)
            break
        else:
            stop = True
            continue
        setups, failure = controls(domain, grammar, replicate, attempt, geometry, occupied)
        write_controls(batch / "private" / "controls" / family, geometry, setups)
        if failure:
            row.update(status="control_shortfall", control_failure=failure)
            stop = True
            continue
        samples = {condition: sampled_rows(domain, grammar, replicate, attempt, condition)
                   for condition in ("S+", "S-")}
        for condition in ("S+", "S-", "B"):
            rows, counts = samples["S+" if condition == "B" else condition]
            fixed[condition] = _sample_fixture(target_domain, grammar, attempt, key, condition,
                                               forks, grid, phases, rows, counts)
        if fixed["S+"]["fastq"] != fixed["B"]["fastq"] or fixed["S+"]["spec"] != fixed["B"]["spec"]:
            raise ValueError("B changes observations shared with S+")
        # Anonymous labels are assigned after geometry admission, independently of the attempts.
        for condition in ("E", "G"):
            fixed[condition] = _fixture(target_domain, grammar, attempt, condition, forks, grid, phases,
                                        structure, key)
        for condition in CONDITIONS:
            fixture = fixed[condition]
            case = fixture["case"]
            if case in dispatch:
                raise ValueError("anonymous case ID collision")
            dispatch[case] = True
            row["cases"][condition] = case
            _materialize_case(batch, fixture, family, geometry, rate_digest)
        row["status"] = "materialized"
    write_json(batch / "private" / "generation.json", {"planned_cases": 30, "families": ledger})
    write_json(batch / "anonymous" / "dispatch.json", sorted(dispatch))
    return ledger
