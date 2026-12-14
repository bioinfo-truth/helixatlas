"""Audit base support on certified paired placements before interpreting local splits."""

from collections import defaultdict
from dataclasses import replace

from scripts.dynamic_local_deconvolution import discover
from scripts.fragment_boundary_solver import solve_boundary
from scripts.fragment_occurrence import solve_supported
from scripts.fragment_occurrence_capacity import fit_capacity


def audit_placed_quality(fit, *, minimum_phred=20, minimum_starts=2,
                         scenario_budget=40_000, boundary_budget=200_000, boundary_solver=solve_boundary):
    """Refit a conditional path minimum when low-quality conflicting calls can be masked.

    Physical owners, all certified layouts, and the original literal evidence are retained.
    A molecule with alternative layouts supplies no independent start support here.
    """
    literal = fit.inference
    growth = literal.growth
    output = {"minimum_phred": minimum_phred, "minimum_independent_starts": minimum_starts,
              "status": literal.status, "minimum_local_paths": literal.minimum_paths,
              "allele_support": [], "masked_calls": []}
    if growth.status != "bounded_complete" or not growth.proofs:
        return output

    shape = discover(growth.molecules)
    sites = {site for site, _ in shape.sites} | set(shape.provisional_sites)
    observations = {raw.pair_id: raw for raw in growth.observations}
    calls = defaultdict(lambda: defaultdict(list))
    possible = defaultdict(set)
    for name, molecule in growth.molecules.items():
        for layout in molecule.local:
            for site, base in layout.observations:
                if site in sites:
                    possible[site].add(base)
        if molecule.symbolic or len(molecule.local) != 1:
            continue
        layout = molecule.local[0]
        raw = observations[name]
        forward, reverse = raw.q1, raw.q2[::-1]
        left, right = layout.starts
        for site, base in layout.observations:
            if site in sites:
                quality = max((ord(arm[site - start]) - 33 for arm, start in ((forward, left), (reverse, right))
                               if 0 <= site - start < len(arm)), default=None)
                calls[site][base].append((name, layout.starts, quality))

    mask = defaultdict(set)
    for site, bases in sorted(possible.items()):
        alleles = calls[site]
        observed_starts = {base: {start for _, start, _ in alleles[base]} for base in sorted(bases)}
        starts = {base: {start for _, start, q in owners if q is not None and q >= minimum_phred}
                  for base, owners in alleles.items()}
        confirmed = [base for base in sorted(starts) if len(starts[base]) >= minimum_starts]
        output["allele_support"].append({"site": site, "confirmed": confirmed,
                                         "provisional": sorted(bases.difference(confirmed)),
                                         "fixed_physical_molecules": {
                                             base: sum(len(fit.owners[name]) for name, _, _ in owners)
                                             for base, owners in sorted(alleles.items())},
                                         "all_fixed_paired_starts": {
                                             base: sorted(values) for base, values in observed_starts.items()},
                                         "high_quality_paired_starts": {
                                             base: sorted(values) for base, values in sorted(starts.items())}})
        for base, owners in sorted(alleles.items()):
            if len(confirmed) != 1 or starts[base] or len(observed_starts[base]) >= minimum_starts:
                continue
            for name, start, quality in owners:
                if quality is not None and quality < minimum_phred:
                    mask[name].add(site)
                    output["masked_calls"].append({"site": site, "base": base, "phred": quality,
                                                   "paired_starts": start, "physical_ids": fit.owners[name]})
    if not mask:
        return output

    molecules = dict(growth.molecules)
    for name, sites_to_mask in mask.items():
        molecule = molecules[name]
        layout = molecule.local[0]
        footprint = tuple(atom for atom in layout.observations if atom[0] not in sites_to_mask)
        molecules[name] = replace(molecule, local=(replace(layout, observations=footprint),))
    relaxed = replace(growth, molecules=molecules)
    if fit.capacity_mode == "compressed":
        result, _ = fit_capacity(relaxed, fit.owners, boundary_budget, path_state=fit.path_state,
                                 boundary_solver=boundary_solver)
    else:
        result = solve_supported(relaxed, fit.ambiguous, scenario_budget, boundary_budget, path_state=fit.path_state,
                                 boundary_solver=boundary_solver)
    output.update(status=result.status, minimum_local_paths=result.minimum_paths)
    return output
