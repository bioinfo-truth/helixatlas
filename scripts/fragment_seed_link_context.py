"""Test which observed branch of one seed extends into the other seed's reads."""
from collections import defaultdict

from scripts.fragment_crossing_context import footprint


def matching_seed_interval(calls, seed, overlap):
    """Return one contiguous high-quality witness in the common coordinate frame."""
    previous = None
    length = 0
    for site in sorted(seed.keys() & calls.keys()):
        base, quality = calls[site]
        if quality < 20 or base != seed[site]:
            continue
        length = length + 1 if previous == site - 1 else 1
        if length == overlap:
            return (site - overlap + 1, site + 1)
        previous = site
    return None


def unlinked_seed_branches(seeds, poses, rows, start_counts, signatures, overlap):
    """Keep registration conditional when only an alternate branch reaches a seed.

    The queried allele and its alternative must each be supported by distinct
    paired starts. A missing bridge alone supplies no evidence for this test.
    Every contrary bridge must itself observe the alternate base and a separate
    contiguous segment of the opposite seed. Repeated starts count only once.
    """
    calls = {
        name: {i: base for i, (base, q) in footprint(rows[name], *poses[name]).items() if q >= 20}
        for name in seeds
    }
    challenges = []
    for source, target in (seeds, seeds[::-1]):
        informative = {}
        for site in sorted(calls[source].keys() - calls[target].keys()):
            base = calls[source][site]
            supported = {b: starts for b, starts in start_counts[site].items() if len(starts) >= 2}
            if base in supported and len(supported) >= 2:
                informative[site] = (base, supported)
        if not informative:
            continue

        bridges = defaultdict(lambda: defaultdict(list))
        for starts, names, molecule in signatures:
            interval = matching_seed_interval(molecule, calls[target], overlap)
            if interval is None:
                continue
            for site in informative.keys() & molecule.keys():
                base, quality = molecule[site]
                if quality >= 20:
                    bridges[site][base].append((starts, names, interval))

        for site, (base, supported) in informative.items():
            evidence = bridges[site]
            if evidence.get(base):
                continue
            alternatives = {}
            for b in sorted(supported.keys() - {base}):
                records = evidence.get(b, ())
                if len({starts for starts, names, interval in records}) >= 2:
                    alternatives[b] = [
                        dict(starts=starts, ids=sorted(names), target_interval=interval)
                        for starts, names, interval in sorted(records)
                    ]
            if alternatives:
                challenges.append(dict(source_seed=source, target_seed=target, site=site,
                    seed_base=base, local_paired_starts={b:sorted(v) for b,v in supported.items()},
                    alternative_bridges=alternatives))
    return challenges
