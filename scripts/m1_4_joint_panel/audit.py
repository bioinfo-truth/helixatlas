"""Independent checks of deterministic rates, geometry and equal-copy controls."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json

from scripts.m1_4_small_batch.protocol import BOUNDS, K, READ, digest, read_json
from scripts.m1_4_small_batch.reference import _records, rc

from .protocol import CONTRACT, object_digest


def audit_rates(path):
    registered = CONTRACT["factor_grid"]
    expected = {(context, (a, b), (c, d), key)
                for context, keys in CONTRACT["contexts"].items() for key in keys
                for a, b, c, d in product(registered, repeat=4)}
    observed = set()
    maxima = defaultdict(lambda: Fraction(1))
    for row in read_json(path):
        context, rows, columns, interaction = (row[key] for key in ("context", "row", "column", "interaction"))
        key = context, tuple(rows), tuple(columns), interaction
        if key not in expected or key in observed:
            raise ValueError("unregistered or duplicate rate design")
        observed.add(key)
        a, b = map(Fraction, rows)
        c, d = map(Fraction, columns)
        w, x, y, z = map(Fraction, CONTRACT["interactions"][interaction])
        acts = tuple(map(Fraction, row["cell_rates"]))
        if acts != (a*c*w, a*d*x, b*c*y, b*d*z):
            raise ValueError("incorrect deterministic cell rates")
        cross = acts[0] * acts[3] / (acts[1] * acts[2])
        maxima[context] = max(maxima[context], cross, 1 / cross)
    if observed != expected or dict(maxima) != {key: Fraction(bound)
                                                 for key, bound in CONTRACT["calibration_bounds"].items()}:
        raise ValueError("incomplete designs or incorrect odds bound")
    return dict(maxima)


def scope(spec):
    """Independent construction of the published assay scope."""
    forks = spec["forks"]
    return object_digest({
        "k": K, "mate_length": READ, "segment_lengths": [len(forks[key]) for key in ("prefix", "middle", "suffix")],
        "branch_lengths": [len(side[0]) for side in forks["branches"]],
        "assay_starts": sorted(spec["assay_starts"]), "sampling_context": spec["sampling_context"],
        "pair_constraints": sorted({json.dumps(row, sort_keys=True)
                                    for row in spec["fragments"].values()}),
    })


def _paths(forks):
    left, right = (sorted(side) for side in forks["branches"])
    return [forks["prefix"] + a + forks["middle"] + b + forks["suffix"]
            for a, b in product(left, right)]


def _blocks(forks):
    values = [forks[key] for key in ("prefix", "middle", "suffix")] + sum(forks["branches"], [])
    return {sha256(min(seq, rc(seq)).encode()).hexdigest() for seq in values}


def _validate_shape(forks, geometry):
    if (any(len(forks[key]) != length for key, length in geometry["lengths"].items())
            or any(len(side) != 2 or any(len(allele) != sum(parts) for allele in side)
                   for side, parts in zip(forks["branches"], geometry["island_parts"], strict=True))):
        raise ValueError("control shape differs from target geometry")
    for side, parts in zip(forks["branches"], geometry["island_parts"], strict=True):
        if len(parts) == 3:
            start, stop = parts[0], sum(parts[:2])
            if (side[0][start:stop] != side[1][start:stop] or
                    any(side[0][i] == side[1][i] for i in (0, start-1, stop, sum(parts)-1))):
                raise ValueError("missing internal junctions in control")
    paths = _paths(forks)
    if geometry["repeat_intervals"]:
        (a, b), (c, d) = geometry["repeat_intervals"]
        if any(path[a:b] != path[c:d] or path[a-1] == path[c-1] or path[b] == path[d]
               or {i for i in range(len(path)-K+1) if path[i:i+K] == path[a:a+K]} != {a, c}
               for path in paths):
            raise ValueError("invalid equal-geometry repeat control")
    return paths


def _audit_control_start(path, label, coordinates, paths, grid, regions):
    origins = read_json(path / f"{label}.json")
    counts = defaultdict(Counter)
    a, b = coordinates
    if not 0 <= a <= b <= len(paths[0])-READ or not BOUNDS[0] <= b-a+READ <= BOUNDS[1]:
        raise ValueError("control start outside FR geometry")
    visited = set()
    for (f1, mate1), (f2, mate2) in zip(_records(path / f"{label}.1.fq", 1),
                                        _records(path / f"{label}.2.fq", 2), strict=True):
        if f1 != f2 or f1 in visited or f1 not in origins:
            raise ValueError("invalid independent control molecules")
        visited.add(f1)
        phase, design = (origins[f1][key] for key in ("phase", "design"))
        if type(phase) is not int or not 0 <= phase < 4 or design not in CONTRACT["interactions"]:
            raise ValueError("invalid control phase or design")
        if (mate1, rc(mate2)) != (paths[phase][a:a+READ], paths[phase][b:b+READ]):
            raise ValueError("control molecule does not replay at the claimed FR start")
        projections = {(p, q, i) for i, source in enumerate(paths) for p, q in grid
                       if source[p:p+READ] == mate1 and source[q:q+READ] == rc(mate2)}
        if {(p, q) for p, q, _ in projections} != {(a, b)}:
            raise ValueError("control FR coordinate is ambiguous")
        if label in CONTRACT["start_layers"]:
            if len(projections) != 1 or not all(
                start <= low < high <= start + READ for start, (low, high) in
                zip((a, b), regions, strict=True)
            ):
                raise ValueError("control does not identify the expected cross-region cell")
        counts[design][phase] += 1
    if visited != origins.keys() or len(visited) > CONTRACT["max_control_molecules_per_start"]:
        raise ValueError("control molecule inventory or resource limit mismatch")
    if counts.keys() != CONTRACT["interactions"].keys():
        raise ValueError("missing control interaction design")
    for design, by_cell in counts.items():
        ordered = [by_cell[cell] for cell in range(4)]
        nominal = list(map(Fraction, CONTRACT["interactions"][design]))
        if min(ordered) <= 0 or any(Fraction(n, sum(ordered)) != w/sum(nominal)
                                   for n, w in zip(ordered, nominal, strict=True)):
            raise ValueError("control direction or exact cell proportions mismatch")
    return len(visited)


def audit_controls(directory, expected_spec):
    geometry = read_json(directory / "geometry.json")
    grid = geometry["named_grid"]
    expected = sorted(expected_spec["assay_starts"])
    forks = expected_spec["forks"]
    left = len(forks["prefix"])
    end_left = left + len(forks["branches"][0][0])
    right = end_left + len(forks["middle"])
    if sorted(grid.values()) != expected or geometry["regions"] != [
        [left, end_left], [right, right + len(forks["branches"][1][0])]
    ]:
        raise ValueError("control coverage or regions differ from target geometry")
    _validate_shape(forks, geometry)
    occupied = _blocks(forks)
    controls = []
    for index in range(1, CONTRACT["controls_per_geometry"]+1):
        path = directory / str(index)
        setup = read_json(path / "structure.json")
        blocks = _blocks(setup["forks"])
        if (setup["index"] != index or setup["cell_copies"] != [1]*4
                or setup["block_sha256"] != sorted(blocks) or len(blocks) != 7 or occupied & blocks):
            raise ValueError("non-independent or non-equal-copy control")
        occupied.update(blocks)
        paths = _validate_shape(setup["forks"], geometry)
        coverage = {label: _audit_control_start(path, label, coord, paths, grid.values(), geometry["regions"])
                    for label, coord in grid.items()}
        controls.append({"index": index, "molecules_by_start": coverage})
    return geometry, controls


def audit_certificate(calibration, rates_path, spec, geometry, context):
    factor = audit_rates(rates_path)[context]
    if calibration != {
        "schema": "helixatlas-cross-region-calibration-v1", "source": f"rates.json#{context}",
        "source_sha256": digest(rates_path), "scope_sha256": scope(spec),
        "independent_molecules_and_starts": True,
        "start_bounds": [{"starts": geometry["named_grid"][key],
                          "max_interaction_odds_factor": float(factor)} for key in CONTRACT["start_layers"]],
    } or spec["sampling_context"] != f"issue-172-rates/{context}":
        raise ValueError("calibration certificate or scope differs from frozen control design")
    return factor
