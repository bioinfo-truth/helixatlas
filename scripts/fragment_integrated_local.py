"""Solve the fragment-local path problem defined by registered physical placements."""

from collections import defaultdict
from dataclasses import asdict

from scripts.dynamic_local_deconvolution import Molecule, Placement
from scripts.fragment_crossing_context import verify_crossing_context
from scripts.fragment_conflict_cover import ConflictFit, solve_stage3_boundary
from scripts.fragment_growth_engine import Anchor, Growth, Layout, Proof
from scripts.fragment_multi_seed import _swap
from scripts.fragment_occurrence import OccurrenceFit, solve_supported
from scripts.fragment_placed_quality import audit_placed_quality
from scripts.fragment_raster import strands
from scripts.fragment_trunk_links import discover, verify_registered


def local_growth(seed, verified, rows):
    positions = dict(verified["placements"])
    positions[seed.pair_id] = [((0, verified["seed_insert"] - 150), False)]
    proofs = defaultdict(list)
    molecules, oriented = {}, {}
    for name, options in positions.items():
        directions = {swapped for _, swapped in options}
        if len(directions) != 1:
            return None
        swapped, = directions
        row = _swap(rows[name]) if swapped else rows[name]
        oriented[name] = row
        arms = strands((row.r1, row.r2))
        footprints = []
        for starts, _ in options:
            bases = {}
            for start, raw in zip(starts, arms, strict=True):
                for site, base in enumerate(raw, start):
                    if bases.setdefault(site, base) != base:
                        raise ValueError(f"inconsistent overlapping paired footprint: {name}")
            footprints.append(Placement(tuple(starts), 150 + starts[1] - starts[0], tuple(sorted(bases.items()))))
        molecules[name] = Molecule(tuple(footprints), ())
    root = Layout(seed.pair_id, tuple(positions[seed.pair_id][0][0]))
    anchors = tuple(Anchor(None, mate, start, (start, start + 150)) for mate, start in enumerate(root.starts))
    proofs[root].append(Proof(0, (root,), anchors, ()))
    for receipt in verified["paired_proofs"]:
        for name in receipt["ids"]:
            layout = Layout(name, tuple(receipt["starts"]))
            for cert in receipt["proofs"]:
                # A compressed recipient shares a witness with its sequence-equivalent
                # owners. The recipient's placement is a choice of this physical owner.
                choices = {Layout(dep, tuple(pos)) for dep, pos in cert["required"]
                           if not (dep in receipt["ids"] and tuple(pos) == layout.starts)}
                choices.add(layout)
                anchors = tuple(Anchor(None if a["parent"] == seed.pair_id else Layout(a["parent"], tuple(a["parent_starts"])),
                                       a["mate"], layout.starts[i], tuple(a["span"])) for i, a in enumerate(cert["anchors"]))
                if any(p.molecule not in positions or
                       all(tuple(pos) != p.starts for pos, _ in positions[p.molecule]) for p in choices):
                    raise ValueError("a certified dependency was lost before the local solve")
                proofs[layout].append(Proof(cert["depth"], tuple(sorted(choices)), anchors, ()))
    if set(proofs) != {Layout(name, tuple(pos)) for name, options in positions.items() for pos, _ in options}:
        raise ValueError("physical placements and proof ledger disagree")
    return Growth("bounded_complete", molecules, {k: tuple(v) for k, v in proofs.items()}, {},
                  tuple(oriented.values()), verified["work"]["paired_proof_operations"])


def solve_verified(seed, verified, rows):
    summary = {"status": verified["status"], "resource_stage": verified.get("resource_stage"), "minimum_paths": None,
               "branch_sites_independent_starts": [], "conditional_quality_paths": None, "symbolic_covers": [],
               "explanations": [], "allele_support": [], "conditional_quality_status": None, "work": 0}
    if verified["status"] != "bounded_complete":
        return summary
    if not verified["placements"]:
        return summary | {"status": "no_local_evidence"}
    growth = local_growth(seed, verified, rows)
    if growth is None:
        return summary | {"status": "orientation_unresolved"}
    ambiguous = tuple(name for name, molecule in growth.molecules.items() if len(molecule.local) > 1)
    inference = solve_supported(growth, ambiguous, 40_000, 200_000, path_state="constraints",
                                boundary_solver=solve_stage3_boundary)
    fit = OccurrenceFit(inference, {name: (name,) for name in growth.molecules}, ambiguous, 0, 0, 0, 0, 0,
                        path_state="constraints")
    quality = audit_placed_quality(fit, boundary_solver=solve_stage3_boundary)
    explanations = [{"minimum_paths": item.fit.minimum_paths, "sites": item.fit.sites,
                     "placements": [(p.molecule, p.starts) for p in item.scenario.layouts],
                     "constraints": [asdict(c) for c in item.constraints]} for item in inference.explanations]
    return summary | {"status": inference.status, "minimum_paths": inference.minimum_paths,
                      "resource_stage": "local_paths_or_allocations" if inference.status == "resource_unresolved" else None,
                      "conditional_quality_status": quality["status"], "conditional_quality_paths": quality["minimum_local_paths"],
                      "allele_support": quality["allele_support"], "explanations": explanations,
                      "branch_sites_independent_starts": [x["site"] for x in quality["allele_support"] if len(x["confirmed"]) >= 2],
                      "work": sum(item.fit.transitions_checked for item in inference.explanations),
                      "symbolic_covers": [asdict(item.fit) for item in inference.explanations if isinstance(item.fit, ConflictFit)]}


def encode(options):
    return [{"ids": [name], "options": [{"starts": pos, "reversed": swapped} for pos, swapped in sorted(values)]}
            for name, values in sorted(options.items()) if values]


def integrated_window(seed, first, patch, rows, config):
    from time import perf_counter
    start = perf_counter()
    observation = discover(seed, first, patch, config)
    searched = perf_counter()
    verified = verify_registered(seed, config, observation, rows)
    candidates = defaultdict(set)
    for item in verified["evidence"]:
        for values in (*item["route_candidates"].values(), *item["other_hypotheses"].values()):
            for name in item["ids"]:
                candidates[name].update(values)
    extend_paired_scope(seed, rows, config, verified, candidates)
    for name, options in verified["placements"].items():
        candidates[name].update(options)
    verify_crossing_context(seed, verified, rows, config.overlap)
    checked = perf_counter()
    result = solve_verified(seed, verified, rows)
    return result | {"seed": seed.pair_id, "seed_insert": verified["seed_insert"], "candidates": encode(candidates),
                     "supported": encode(verified["placements"]), "fragment_evidence": verified,
                     "search_seconds": searched-start, "verify_seconds": checked-searched, "solve_seconds": perf_counter()-checked}


def extend_paired_scope(seed, rows, config, verified, candidates):
    """Four-round paired walks can reach beyond the initial shape patch.

    Use their own ancestry, then apply the same seed-junction and physical-pair
    certificate conditions. Keep discovery proposals apart from certified placements.
    """
    from scripts.fragment_frontier_context import ancestral_scope
    from scripts.fragment_frontier_postings import PackedTargetPostings
    from scripts.fragment_pair_frontier import PairedFrontier
    graph = PairedFrontier(seed, verified["seed_insert"] - 150, rows.values(), config)
    views = ("contiguous",)
    frontier = graph.extend(views, target_postings=PackedTargetPostings(graph, views))
    evidence, proposed = [], defaultdict(set)
    for pair, choices in frontier.placements.items():
        for name in graph.members[pair]:
            proposed[name].update((c.starts, c.reversed) for c in choices)
            candidates[name].update(proposed[name])
    for group, orientations in sorted(ancestral_scope(frontier).items()):
        ends = [{"reversed": rev, "mate": mate, "start": start}
                for (rev, mate), positions in sorted(frontier.observations[group].items()) if rev in orientations
                for start in sorted(positions)]
        evidence.append({"ids": graph.members[graph.pairs[group]], "open_ends": ends})
    extension = {"status": "bounded_complete", "seed_insert": verified["seed_insert"], "placements": {},
                 "work": {}, "contacts": verified.get("contacts", []), "evidence": evidence}
    if not evidence or "contacts" not in verified:
        return
    if config.factor_registered_proofs:
        extension["family_post_registration"] = verified["evidence"]
        extension["family_scope"] = {"initial": verified["placements"],
                                     "proposed": {n: sorted(p) for n, p in proposed.items()}}
    extension = verify_registered(seed, config, extension, rows)
    receipts = []
    supported = {name: set(values) for name, values in verified["placements"].items()}
    # Only complete frontiers at both observed starts can add a placement through
    # this route. Check its ancestors in depth order before admitting a descendant.
    ordered = sorted(((cert["depth"], receipt, cert) for receipt in extension.get("paired_proofs", ())
                      for cert in receipt["proofs"]), key=lambda row: row[0])
    for _, receipt, cert in ordered:
        pose = tuple(receipt["starts"]), receipt["reversed"]
        ids = [name for name in receipt["ids"] if pose in proposed.get(name, ())]
        if not ids:
            continue
        if any(not any(p == tuple(pos) for p, _ in supported.get(name, ()))
               for name, pos in cert["required"] if name not in receipt["ids"]):
            continue
        for name in ids:
            supported.setdefault(name, set()).add(pose)
        receipts.append({"ids": ids, "starts": pose[0], "reversed": pose[1], "proofs": [cert]})
    verified.setdefault("paired_proofs", []).extend(receipts)
    verified["placements"] = {name: sorted(poses) for name, poses in supported.items()}
    if config.factor_registered_proofs:
        verified["extended_registered_proof_language"] = extension.get("registered_proof_language")
    verified["extended_frontier"] = {"rounds": frontier.rounds, "status": extension["status"],
                                     "ancestry": evidence, "work": extension["work"]}
    if extension["status"] != "bounded_complete":
        verified["status"] = extension["status"]
        verified["resource_stage"] = extension.get("resource_stage")
