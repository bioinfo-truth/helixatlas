"""Supplement an existing sequence-only deck without hiding disclosed hard cases.

The frozen distant-template selector is called unchanged on the complete input.
Its full support denominators are retained. Existing seed identities are excluded
only when choosing supplementary seeds; they remain observations and starts.
"""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path

from scripts import fragment_stage4_distant_templates as frozen


FROZEN_SELECTOR_SHA256 = "218ac327cb61bb4e13daccf55b1dcd7339f8cfb741574ca96659ae031923e3ac"


def supplement(manifest, sentinel_catalog, existing_screen, output=None, *, max_families=8, retained_screen=None):
    if frozen.file_sha(Path(frozen.__file__)) != FROZEN_SELECTOR_SHA256:
        raise ValueError("supplement requires the reviewed, unchanged distant-template selector")
    existing = frozen.read_json(existing_screen)
    if existing.get("freeze_sha") != frozen.file_sha(manifest) or existing.get("reference_used") is True:
        raise ValueError("existing sequence-only deck belongs to another frozen sample")
    retained_deck = frozen.read_json(retained_screen) if retained_screen is not None else existing
    if retained_deck.get("freeze_sha") != frozen.file_sha(manifest) or retained_deck.get("reference_used") is True:
        raise ValueError("retained sequence-only deck belongs to another frozen sample")
    retained = retained_deck["selected"]
    if any(len(item.get("seeds", ())) != 2 for item in [*retained, *existing["selected"]]):
        raise ValueError("existing pairs must retain their two physical seed identities")
    retained_pairs = {frozenset(item["seeds"]) for item in retained}
    if any(frozenset(item["seeds"]) not in retained_pairs for item in existing["selected"]):
        raise ValueError("retained deck must include every regular first-round pair")
    # Only the regular first-round identities are reserved. An earlier sentinel
    # remains in the deck, but its unreserved seed may participate in another
    # explicitly correlated test of this same source family.
    excluded = {name for item in existing["selected"] for name in item["seeds"]}
    # This call evaluates ALL starts, including the already selected identities.
    baseline = frozen.select(manifest, sentinel_catalog, max_families=max_families)
    catalog = frozen.read_json(sentinel_catalog)
    families = catalog["families"]
    material, paths = frozen._material(manifest)
    pools = [[defaultdict(set), defaultdict(set)] for _ in families]
    for index, flags, row in frozen._read_matches(paths, families):
        if flags not in (1, 2):
            continue
        offset = frozen.eligible(row, material["geometry"])
        if offset is None or len(frozen.core_relative_starts(row, families[index]["shared_word"], offset)) != 1:
            continue
        pools[index][0 if flags == 1 else 1][row.r1, row.r2].add(row.pair_id)
    used, used_families, added, audits = set(excluded), set(), [], []
    for index, family in enumerate(families):
        original = baseline["family_counts"][index]
        # One representative per remaining observed sequence. No reserved ID is
        # removed from the frozen support counts or independent-start counts.
        choices = [sorted(min(ids-used) for ids in side.values() if ids-used) for side in pools[index]]
        label = family.get("repeat_family", family["id"])
        audits.append(dict(template=family["id"], family=label,
            full_support=original, available_seed_identities=list(map(len, choices))))
        if not original["both_sides_qualified"] or label in used_families or len(added) == max_families:
            continue
        pair = next(((a,b) for a in choices[0] for b in choices[1] if a != b and a not in used and b not in used and frozenset((a,b)) not in retained_pairs), None)
        if pair:
            used.update(pair)
            used_families.add(label)
            added.append(dict(seeds=list(pair), template=family["id"], family=label,
                strata=["reference_developed_distant_38", "disclosed_error_sentinel"],
                shared_word=family["shared_word"]))
    existing_families = {item.get("family") for item in retained if item.get("family") is not None}
    result = dict(schema="helixatlas.distant-error-sentinel-selection.v1",
        freeze_sha=frozen.file_sha(manifest), reference_used=False,
        existing_screen_sha256=frozen.file_sha(existing_screen), sentinel_catalog_sha256=frozen.file_sha(sentinel_catalog),
        retained_screen_sha256=frozen.file_sha(retained_screen) if retained_screen is not None else frozen.file_sha(existing_screen),
        exclusion_scope="regular_first_round_seed_identities_only",
        frozen_selector_sha256=FROZEN_SELECTOR_SHA256,
        excluded_seed_identities=sorted(excluded), support_observations_removed=0,
        retained_pair_count=len(retained), supplemental_pair_count=len(added),
        supplemental_family_count=len(used_families),
        same_family_retests=sum(item["family"] in existing_families for item in added),
        reused_prior_sentinel_identities=sorted({n for item in added for n in item["seeds"]} &
            ({n for item in retained for n in item["seeds"]}-excluded)),
        family_counts=audits, supplemental_selected=added, selected=[*retained, *added])
    if output is not None:
        frozen.write_json(output, result)
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("sentinel_catalog", type=Path)
    parser.add_argument("existing_screen", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--max-families", type=int, default=8)
    parser.add_argument("--retained-screen", type=Path)
    supplement(**vars(parser.parse_args()))
