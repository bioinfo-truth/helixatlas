"""Sample the registered grammars and reject using literal/structural checks only."""

from hashlib import sha256
import hmac
from itertools import product
import json
from secrets import token_bytes

from .protocol import (ATTEMPTS, BOUNDS, CONDITIONS, GRAMMARS, K, MAX_CANDIDATES, READ,
                       VERSION, write_json)

DNA = "ACGT"
COMPLEMENT = str.maketrans(DNA, "TGCA")
STRUCTURE_VERSION = "helixatlas-163/v1"
ANONYMITY_FILE = "anonymity.json"


def reverse_complement(bases):
    return bases.translate(COMPLEMENT)[::-1]


class CounterSHA256:
    """SHA-256 counter v1. Use 64-bit words with rejection to avoid modulo bias."""

    def __init__(self, key):
        self.key = key
        self.counter = 0

    def below(self, bound):
        ceiling = (1 << 64) // bound * bound
        while True:
            block = sha256(self.key + self.counter.to_bytes(8, "big")).digest()
            self.counter += 1
            word = int.from_bytes(block[:8], "big")
            if word < ceiling:
                return word % bound

    def between(self, low, high):
        return low + self.below(high - low + 1)

    def token(self, prefix):
        return prefix + "".join(f"{self.below(1 << 48):012x}" for _ in range(2))

    def sequence(self, length):
        return "".join(DNA[self.below(4)] for _ in range(length))

    def shuffle(self, rows):
        for index in range(len(rows) - 1, 0, -1):
            other = self.below(index + 1)
            rows[index], rows[other] = rows[other], rows[index]


def stream(domain, grammar, attempt, label):
    key = sha256(f"{STRUCTURE_VERSION}|{domain}|{grammar}|{attempt:02}|{label}".encode()).digest()
    return CounterSHA256(key)


def _private_stream(seed, domain, grammar, attempt, label):
    context = f"{VERSION}|{domain}|{grammar}|{attempt:02}|{label}".encode()
    return CounterSHA256(hmac.digest(seed, context, "sha256"))


class Reject(ValueError):
    """A registered, prediction-independent rejection of one sampled mother."""


def _island(rng, length):
    a = rng.sequence(length)
    first, last = (DNA.replace(base, "")[rng.below(3)] for base in (a[0], a[-1]))
    return a, first + rng.sequence(length - 2) + last


def _branches(rng, grammar):
    if grammar == "internal-rejoins":
        first = _island(rng, rng.between(18, 24))
        join = rng.sequence(rng.between(40, 58))
        second = _island(rng, rng.between(18, 24))
        alleles = sorted(a + join + b for a, b in zip(first, second, strict=True))
        return alleles, [len(first[0]), len(join), len(second[0])]
    size = rng.between(18, 30)
    return sorted(_island(rng, size)), [size]


def _grid(rng, regions, length, internal):
    (left, end_left), (right, end_right) = regions
    # Inclusive offsets from the named region boundaries. Lexicographic rows.
    tables = (
        ("cross-a", left - 26, left - 4, right - 28, right - 5),
        ("cross-b", left - 26, left - 4, right - 28, right - 5),
        ("left", left - 90, left - 47, left - 12, left - 1),
        ("middle", end_left + 4, end_left + 14, right - 159, right - 152),
        ("right", right - 122, right - 97, right - 31, right - 6),
        ("empty", end_right + 5, end_right + 13, end_right + 35, end_right + 48),
    )
    if internal:
        tables += (
            ("left-b", left - 90, left - 47, left - 12, left - 1),
            ("right-y", right - 122, right - 97, right - 31, right - 6),
        )
    picked = {}
    for name, min_a, max_a, min_b, max_b in tables:
        rows = [(a, b) for a, b in product(range(min_a, max_a + 1), range(min_b, max_b + 1))
                if 0 <= a <= b <= length - READ and BOUNDS[0] <= b - a + READ <= BOUNDS[1]
                and all(a != p and b != q for p, q in picked.values())]
        if not rows:
            raise Reject(f"no legal offset for {name}")
        picked[name] = rows[rng.below(len(rows))]
    return picked


def _check_grid(grid, regions):
    expected = {"cross-a": (True, True), "cross-b": (True, True), "left": (True, False),
                "middle": (False, False), "right": (False, True), "empty": (False, False),
                "left-b": (True, False), "right-y": (False, True)}
    for name, (a, b) in grid.items():
        reads = [(a, a + READ), (b, b + READ)]
        touches = tuple(any(p < high and low < q for p, q in reads) for low, high in regions)
        if touches != expected[name]:
            raise Reject(f"unregistered branch contact for {name}")
        for touched, (low, high), (p, q) in zip(touches, regions, reads, strict=True):
            if touched and not p <= low < high <= q:
                # The left seed can cover its sole branch with its second mate.
                if name not in {"left", "left-b"} or not b <= low < high <= b + READ:
                    raise Reject(f"incomplete discriminating coverage for {name}")
    left, middle, right = (grid[key] for key in ("left", "middle", "right"))
    if not left[0] < middle[0] < left[1] + READ or not middle[0] < right[0] < middle[1] + READ:
        raise Reject("E does not extend the seed via the shared corridor")
    if any(not (left[0] < grid[key][1] + READ and grid[key][0] < left[1] + READ)
           for key in ("cross-a", "cross-b")):
        raise Reject("a cross-region observation cannot join the seed window")
    if "left-b" in grid:
        a, b = grid["left-b"]
        p, q = grid["right-y"]
        if not (a < left[1] + READ and left[0] < b + READ and p < right[1] + READ
                and right[0] < q + READ and p < middle[1] + READ and middle[0] < q + READ):
            raise Reject("supplemental single-side windows do not join the seed component")


def mother(domain, grammar, attempt):
    rng = stream(domain, grammar, attempt, "structure")
    letters = stream(domain, grammar, attempt, "letters")
    prefix = letters.sequence(rng.between(150, 170))
    left, left_parts = _branches(letters, grammar)
    middle = letters.sequence(rng.between(190, 230))
    right, right_parts = _branches(letters, grammar)
    suffix = letters.sequence(rng.between(202, 230))
    repeats = []
    if grammar == "repeated-occurrence":
        repeat = letters.sequence(rng.between(32, 48))
        mid_at, out_at = rng.between(54, 70), rng.between(147, 153)
        repeats = [(offset, offset + len(repeat)) for offset in (mid_at, out_at)]
        if middle[mid_at - 1] == suffix[out_at - 1] or middle[mid_at + len(repeat)] == suffix[out_at + len(repeat)]:
            raise Reject("repeat flanks must distinguish both occurrences")
        middle = middle[:mid_at] + repeat + middle[mid_at + len(repeat):]
        suffix = suffix[:out_at] + repeat + suffix[out_at + len(repeat):]
    end_left = len(prefix) + len(left[0])
    start_right = end_left + len(middle)
    end_right = start_right + len(right[0])
    regions = [(len(prefix), end_left), (start_right, end_right)]
    grid = _grid(stream(domain, grammar, attempt, "grid"), regions, end_right + len(suffix),
                 grammar == "internal-rejoins")
    _check_grid(grid, regions)
    phases = [prefix + a + middle + b + suffix for a, b in product(left, right)]
    repeat_intervals = [(base + a, base + b) for base, (a, b) in zip((end_left, end_right), repeats)]
    if repeat_intervals:
        (low, high), (out_low, out_high) = repeat_intervals
        if not grid["middle"][0] < low < high < grid["middle"][0] + READ:
            raise Reject("corridor repeat lacks a read extending into its distinct flanks")
        word = phases[0][low:low + K]
        if any(_starts(path, word) != {low, out_low} for path in phases):
            raise Reject("repeat anchor must have exactly its two registered occurrences")
        # The distal occurrence must remain unobserved in E, even with the full right mate.
        if grid["right"][1] + READ > out_low:
            raise Reject("distal repeat is covered in the equivalence control")
    forks = dict(prefix=prefix, middle=middle, suffix=suffix, branches=[left, right])
    return forks, grid, phases, {"regions": regions, "island_parts": [left_parts, right_parts],
                                 "repeat_intervals": repeat_intervals, "named_grid": grid}


def _starts(path, literal):
    found = set()
    offset = path.find(literal)
    while offset != -1:
        found.add(offset)
        offset = path.find(literal, offset + 1)
    return found


def _mates(path, a, b):
    return path[a:a + READ], reverse_complement(path[b:b + READ])


def _fastq(rows, mate):
    return "".join(f"@{fragment}/{mate + 1}\n{pair[mate]}\n+\n{'I' * READ}\n"
                   for fragment, pair in rows).encode("ascii")


def _internal_witnesses(observed, origins, phases, structure):
    """Require actual oriented mate literals on each allele of both shared-island junctions."""
    proof = []
    for side, ((low, high), (first, shared, _)) in enumerate(
        zip(structure["regions"], structure["island_parts"], strict=True)
    ):
        join, split = low + first, low + first + shared
        phase_pair = (0, 2) if side == 0 else (0, 1)
        for junction, boundary, edge in (("rejoin", join, join - 1), ("resplit", split, split - K)):
            variants = [phases[p][edge:edge + K + 1] for p in phase_pair]
            shared_words = [word[1:] if junction == "rejoin" else word[:-1] for word in variants]
            if variants[0] == variants[1] or shared_words[0] != shared_words[1]:
                raise Reject("internal junction lacks a shared directed state and two distinct edges")
            for allele, variant in enumerate(variants):
                witnesses = []
                for fragment, reads in observed:
                    for mate, start in enumerate(origins[fragment]["starts"]):
                        literal = reads[mate] if mate == 0 else reverse_complement(reads[mate])
                        if not (start <= edge and edge + K + 1 <= start + READ):
                            continue
                        if (literal[edge - start:edge + K + 1 - start] == variant
                                and literal == phases[phase_pair[allele]][start:start + READ]):
                            offset = edge - start if mate == 0 else start + READ - edge - K - 1
                            witnesses.append({"fragment_id": fragment, "mate": mate + 1,
                                              "strand": "+" if mate == 0 else "-",
                                              "mate_path_interval": [start, start + READ],
                                              "mate_raw_edge_interval": [offset, offset + K + 1]})
                if not witnesses:
                    raise Reject("an internal junction allele has no raw mate witness")
                proof.append({"side": side, "allele": allele, "branch_interval": [low, high],
                              "shared_interval": [join, split], "junction": junction, "boundary": boundary,
                              "edge_interval": [edge, edge + K + 1], "edge_literal": variant,
                              "shared_state": shared_words[allele], "mates": witnesses})
    return proof


def _fixture(domain, grammar, attempt, condition, forks, grid, phases, structure, anonymity_seed):
    # Phase indices are AX, AY, BX, BY after lexicographic allele ordering.
    designs = {
        "G": (1, [[("left", 0, 0), ("cross-a", 0, 0), ("cross-b", 0, 0)]]),
        "K": (3, [[("left", 0, 0), ("cross-a", 0, 0), ("cross-a", 0, 1), ("cross-a", 1, 0)]]),
        "E": (1, [[("left", 1, 0), ("middle", 1, 0), ("right", 2, 0)],
                  [("left", 0, 0), ("middle", 0, 0), ("right", 0, 0)]]),
    }
    control = "K" if condition == "R" else condition
    copies, layouts = designs[control]
    if grammar == "internal-rejoins":
        side_sources = [(2, 1), (3, 3)] if condition == "E" else [(3, 3)]
        layouts = [rows + [("left-b", left, 0), ("right-y", right, 0)]
                   for rows, (left, right) in zip(layouts, side_sources, strict=True)]
    labels = _private_stream(anonymity_seed, domain, grammar, attempt, "molecules-" + control)
    ids = [labels.token("f") for _ in layouts[0]]
    order = list(range(len(ids)))
    _private_stream(anonymity_seed, domain, grammar, attempt, "order-" + control).shuffle(order)
    capacity = "one-per-slot" if condition == "K" else "unlimited"
    case = _private_stream(anonymity_seed, domain, grammar, attempt, "case-" + condition).token("a")
    payloads, sources, junctions = [], [], []
    for source_index, rows in enumerate(layouts):
        observed = []
        by_id = {}
        for fragment, (key, phase, copy) in zip(ids, rows, strict=True):
            a, b = grid[key]
            reads = _mates(phases[phase], a, b)
            for mate, (literal, expected) in enumerate(zip((reads[0], reverse_complement(reads[1])), (a, b))):
                available = {row[mate] for row in grid.values()}
                if set().union(*(_starts(path, literal) for path in phases)) & available != {expected}:
                    raise Reject("a mate has multiple registered coordinates or lacks its registered coordinate")
            observed.append((fragment, reads))
            by_id[fragment] = {"phase": phase, "copy": copy, "starts": [a, b]}
        payloads.append(tuple(_fastq([observed[i] for i in order], mate) for mate in (0, 1)))
        x = {"E": source_index, "K": 2, "G": 1}[control]
        sources.append({"x": x, "origins": by_id, "order": [ids[i] for i in order]})
        if grammar == "internal-rejoins":
            junctions.append(_internal_witnesses(observed, by_id, phases, structure))
    if len(set(ids)) != len(ids) or any(raw != payloads[0] for raw in payloads):
        raise Reject("anonymous IDs collide or E does not replay byte-identical observations")
    observation = {
        "r1": "1.fq", "r2": "2.fq", "forks": forks | {"marginal_copies": copies},
        "seed_fragment_id": ids[0], "assay_starts": sorted(grid.values()),
        "fragments": {name: {"orientation": "FR", "library_span_bp": BOUNDS, "observed_span_bp": None}
                      for name in ids},
    }
    return {"case": case, "condition": condition, "capacity": capacity, "spec": observation,
            "fastq": payloads[0], "hidden": sources, "junction_witnesses": junctions}


def family(domain, grammar, attempt, anonymity_seed):
    forks, grid, phases, structure = mother(domain, grammar, attempt)
    cases = [_fixture(domain, grammar, attempt, condition, forks, grid, phases, structure, anonymity_seed)
             for condition in CONDITIONS]
    # K/R share entire anonymous observation bytes; only dispatch capacity and case key differ.
    if (cases[1]["spec"], cases[1]["fastq"]) != (cases[2]["spec"], cases[2]["fastq"]):
        raise Reject("capacity pair does not share the same observation")
    params = sha256(json.dumps(structure, sort_keys=True).encode()).hexdigest()
    block_hashes = sorted({sha256(seq.encode()).hexdigest() for seq in (
        forks["prefix"], forks["middle"], forks["suffix"], *forks["branches"][0], *forks["branches"][1],
    )})
    return cases, structure | {"parameter_sha256": params, "block_sha256": block_hashes}


def materialize_case(directory, fixture):
    case = fixture["case"]
    target = directory / case
    target.mkdir()
    write_json(target / "panel.json", {"k": K, "mate_length": READ, "max_candidates": MAX_CANDIDATES,
                                        "cases": [case]})
    write_json(target / f"{case}.json", fixture["spec"])
    for name, raw in zip(("1.fq", "2.fq"), fixture["fastq"], strict=True):
        (target / name).write_bytes(raw)


def generate(anonymous, private, *, domain="registered-public-small-batch", anonymity_seed=None):
    if anonymity_seed is None:
        anonymity_seed = token_bytes(32)
    if len(anonymity_seed) != 32:
        raise ValueError("anonymization seed must be 32 bytes")
    write_json(private / ANONYMITY_FILE, {"seed_hex": anonymity_seed.hex(), "derivation": VERSION})
    ledger, dispatched = [], {}
    params, blocks = set(), set()
    stopped = False
    for grammar in GRAMMARS:
        row = {"family": grammar, "planned_cases": list(CONDITIONS), "attempts": [], "materialized": {}}
        ledger.append(row)
        if stopped:
            row["status"] = "not_started_after_family_shortfall"
            continue
        for attempt in range(1, ATTEMPTS + 1):
            try:
                cases, structure = family(domain, grammar, attempt, anonymity_seed)
                if structure["parameter_sha256"] in params or blocks.intersection(structure["block_sha256"]):
                    raise Reject("mother parameters or complete block duplicate an admitted family")
                names = {fixture["case"] for fixture in cases}
                if len(names) != len(cases) or names.intersection(dispatched):
                    raise Reject("case key collision")
            except Reject as error:
                row["attempts"].append({"attempt": attempt, "status": "rejected", "reason": str(error)})
                continue
            row["attempts"].append({"attempt": attempt, "status": "accepted"})
            row["status"], row["structure"] = "materialized", structure
            params.add(structure["parameter_sha256"])
            blocks.update(structure["block_sha256"])
            for fixture in cases:
                materialize_case(anonymous, fixture)
                name, condition = fixture["case"], fixture["condition"]
                row["materialized"][condition] = name
                dispatched[name] = fixture["capacity"]
                write_json(private / f"{name}.json", {"family": grammar, "condition": condition,
                                                        "hidden": fixture["hidden"],
                                                        "junction_witnesses": fixture["junction_witnesses"]})
            break
        else:
            row["status"] = "family_shortfall"
            stopped = True
    write_json(private / "generation.json", {"ledger": ledger, "planned_cases": 12, "domain": domain,
                                             "structure_prng": STRUCTURE_VERSION,
                                             "anonymity_seed_file": ANONYMITY_FILE})
    return dict(sorted(dispatched.items()))
