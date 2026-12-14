"""Complete an open local crossing using independently registered paired footprints."""
from collections import defaultdict
from functools import lru_cache

from scripts.fragment_crossing_context import footprint


def candidate_poses(window):
    return {name: {(tuple(option["starts"]), option["reversed"]) for option in group["options"]}
            for group in window.get("candidates", ()) for name in group["ids"]}


def agrees_over(first, second, start, stop):
    return all(i in first and i in second and first[i][0] == second[i][0] for i in range(start, stop))


def consistent_allele_run(first, second, start, stop):
    # Every intervening coordinate is observed by both physical fragments.
    # A low-Q disagreement stays in the raw footprint for the path solver.
    return all(i in first and i in second and
               (first[i][0] == second[i][0] or min(first[i][1], second[i][1]) < 20)
               for i in range(start, stop))


def close_crossings(window, other, known, rows, move_other, overlap):
    """All witnesses are fixed in this joint scenario before testing any open arm."""
    local = window.get("fragment_evidence", {})
    contested = local.get("open_crossings", ())
    if not contested:
        return {}, []
    here = candidate_poses(window)
    there = candidate_poses(other)
    local_owners = {window["seed"]} | {n for g in window["supported"] for n in g["ids"]}
    # Equivalent anchor observations can share the literal flank comparison.
    representatives = {}
    for name, (starts, reverse) in sorted(known.items()):
        row = rows[name]
        signature = starts, reverse, row.r1, row.r2, row.q1, row.q2
        representatives.setdefault(signature, []).append(name)
    other_owners = {other["seed"]} | {n for g in other["supported"] for n in g["ids"]}
    roots = []
    for names in representatives.values():
        roots.append(next((n for n in names if n in other_owners), names[0]))
    receipts = defaultdict(list)
    for batch in local.get("pre_context_proofs", ()):
        for owner in batch["ids"]:
            for proof in batch["proofs"]:
                receipts[(owner, tuple(batch["starts"]), batch["reversed"])].append(proof)

    @lru_cache(maxsize=None)
    def calls(name):
        return footprint(rows[name], *known[name])

    def witness(candidate, sites, pose):
        first, last = min(sites), max(sites)
        # The query and its alternate-path witness must directly observe the
        # entire differing run. The return flanks can extend beyond the query.
        if not any(s <= first and last < s + 150 for s in pose[0]):
            return None
        alternate = [n for n in sorted(roots) if known[n][0] != pose[0]
                     and all(i in calls(n) and calls(n)[i][1] >= 20 and candidate[i][1] >= 20 for i in sites)
                     and consistent_allele_run(candidate,calls(n),first,last+1)]
        root = calls(window["seed"])
        main = [n for n in sorted(roots) if known[n][0] != pose[0]
                and all(i in calls(n) and calls(n)[i][1] >= 20 and calls(n)[i][0] == root[i][0] for i in sites)]
        for alt in alternate:
            for base in main:
                if known[base][0] == known[alt][0] or not ({alt, base} & other_owners):
                    continue
                if (all(i in calls(alt) and i in calls(base) for i in range(first,last+1))
                    and agrees_over(calls(alt),calls(base),first-overlap,first)
                    and agrees_over(calls(alt),calls(base),last+1,last+1+overlap)):
                    return dict(alternate=alt, main=base, sites=sorted(sites),
                                flanks=[(first-overlap,first),(last+1,last+1+overlap)])
        return None

    added, ledger = {}, []
    for record in contested:
        n = record["id"]
        if n in known or len(here.get(n, ())) != 1:
            continue
        pose, = here[n]
        if {move_other(p) for p in there.get(n, ())} != {pose}:
            continue
        # Never promote a descendant whose original physical dependencies
        # have not survived in exactly this frame.
        proofs = [p for p in receipts[n,*pose] if all(
            parent == n or (parent in local_owners and parent in known and known[parent][0] == tuple(starts))
            for parent,starts in p["required"])]
        if not proofs:
            continue
        candidate = footprint(rows[n], *pose)
        conflicts = [c for c in record["conflicts"] if (tuple(c["starts"]),c["reversed"]) == pose]
        if len(conflicts) != 1:
            continue
        # open_crossing reports the first open mate. Independently examine BOTH
        # mates so a return on one arm cannot hide a second unresolved arm.
        root = calls(window["seed"])
        arm_witnesses=[]
        for start in pose[0]:
            sites=[i for i in range(start,start+150) if i in root and i in candidate
                   and min(root[i][1],candidate[i][1])>=20 and root[i][0]!=candidate[i][0]]
            if len(sites)>=2:
                proof=witness(candidate,sites,pose)
                if proof is None:
                    break
                arm_witnesses.append(proof)
        else:
            if arm_witnesses:
                added[n]=pose
                ledger.append(dict(id=n, starts=pose[0], reversed=pose[1], seed=window["seed"],
                                   local_proof=proofs[0], returns=arm_witnesses))
    return added, ledger
