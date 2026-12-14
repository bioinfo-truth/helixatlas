"""Audit continuation on both sides of a shared walk before using a local placement."""

from collections import defaultdict
from functools import lru_cache

from scripts.fragment_raster import strands


def footprint(row, starts, reversed_order):
    ends, qualities = (row.r1, row.r2), (row.q1, row.q2)
    if reversed_order:
        ends, qualities = ends[::-1], qualities[::-1]
    # The overlapping mates of a single physical layout have already been checked.
    calls = {}
    for start, arm, qual in zip(starts, strands(ends), (qualities[0], qualities[1][::-1]), strict=True):
        for i, base in enumerate(arm):
            site = start + i
            q = ord(qual[i]) - 33 if qual else 0
            if site not in calls or calls[site][1] < q:
                calls[site] = base, q
    return calls


def identical_runs(root, child):
    runs = []
    for site in sorted(root.keys() & child.keys()):
        if root[site][0] != child[site][0]:
            continue
        if runs and runs[-1][1] == site:
            runs[-1] = runs[-1][0], site + 1
        else:
            runs.append((site, site + 1))
    return runs


def open_crossing(root, arm, k, linked_crossings, unregistered_arm):
    """Look for a return to common sequence on the arm carrying the differences."""
    if not linked_crossings and unregistered_arm is None:
        return None
    differences = sorted(i for i in root.keys() & arm.keys()
                         if root[i][0] != arm[i][0] and min(root[i][1], arm[i][1]) >= 20)
    if len(differences) < 2:
        return None
    paths = [(a, b) for a, b in identical_runs(root, arm) if b - a >= k]
    if any(b <= differences[0] for _, b in paths) and any(a > differences[-1] for a, _ in paths):
        return None
    return dict(crossings=linked_crossings, unregistered_arm=unregistered_arm,
                conflicting_sites=differences, matching_runs=paths)


def verify_crossing_context(seed, verified, rows, k):
    if not verified.get("paired_proofs"):
        return
    seed_starts = (0, verified["seed_insert"] - len(seed.r1))
    root = footprint(seed, seed_starts, False)
    template = "".join(root[i][0] for i in range(max(root) + 1))
    cores = set()
    for contact in verified["contacts"]:
        word = contact["core"]
        at = template.find(word)
        while at >= 0:
            cores.add((at, at + len(word)))
            at = template.find(word, at + 1)

    registered = {name: {(port["reversed"], port["mate"], port["start"]) for port in record["open_ends"]}
                  for record in verified["evidence"] for name in record["ids"]}

    @lru_cache(maxsize=None)
    def check(name, starts, rev):
        width = len(rows[name].r1)
        child = footprint(rows[name], starts, rev)
        # Either mate may register the physical fragment at a shared walk.
        # To close a divergent arm, both flanks must be observed on that arm.
        shared = identical_runs(root, child)
        linked = sorted((a, b) for a, b in cores
                        if any(min(b, hi) - max(a, lo) >= k for lo, hi in shared))
        for mate, start in enumerate(starts):
            band = start, start + width
            arm = {i: call for i, call in child.items() if band[0] <= i < band[1]}
            missing = None if (rev, mate, start) in registered.get(name, ()) else band
            conflict = open_crossing(root, arm, k, linked, missing)
            if conflict:
                return conflict
        return None

    contested = {name: [(tuple(pos), rev) for pos, rev in options if check(name, tuple(pos), rev)]
                 for name, options in verified["placements"].items()}
    if not any(contested.values()):
        return
    kept = defaultdict(set)
    filtered = []
    # A downstream certificate is valid only if every physical parent placement
    # it uses still has a valid seed-rooted witness.
    ordered = sorted(((cert["depth"], batch, cert) for batch in verified["paired_proofs"]
                      for cert in batch["proofs"]), key=lambda rec: rec[0])
    for _, batch, cert in ordered:
        starts = tuple(batch["starts"])
        ids = []
        if any(name != seed.pair_id and name not in batch["ids"] and
               not any(pos == tuple(required) for pos, _ in kept[name])
               for name, required in cert["required"]):
            continue
        for name in batch["ids"]:
            direction = batch["reversed"]
            if contested.get(name):
                continue
            ids.append(name)
            kept[name].add((starts, direction))
        if ids:
            filtered.append(dict(ids=ids, starts=starts, reversed=batch["reversed"], proofs=[cert]))
    # Keep the physical owner's entire set of conditional local positions.
    # An open alternative cannot make another candidate a unique call.
    verified["open_crossings"] = [
        dict(id=name, options=verified["placements"][name], conflicts=[
            dict(starts=pos, reversed=rev, **check(name, pos, rev)) for pos, rev in contested[name]])
        for name in sorted(contested) if contested[name]]
    verified["pre_context_proofs"] = verified["paired_proofs"]
    verified["paired_proofs"] = filtered
    verified["placements"] = {n: sorted(poses) for n, poses in kept.items() if poses}
