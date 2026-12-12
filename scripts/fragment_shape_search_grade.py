"""Grade the paired local-runtime experiment against a sealed, complete report."""
from argparse import ArgumentParser
from pathlib import Path

from scripts.fragment_atlas_compare import compare
from scripts.fragment_whole_runstate import read_json, write_json


def grade(baseline, candidate, target_fraction):
    comparison = compare(baseline, candidate)
    checks = {key: not comparison[key] for key in (
        'missing_windows', 'extra_windows', 'changes_to_window_evidence', 'missing_pairs',
        'extra_pairs', 'changed_legacy_pair_records', 'changed_origin_annotations')}
    checks.update(projection=comparison['projection_equal'], enrollment=comparison['enrollment_equal'],
                  molecule_count=len(set(comparison['supported_ids'])) == 1,
                  logical_work=comparison['windows_with_changed_work'] == 0,
                  all_pairs_have_origin=comparison['comparable_origin_annotations'] == comparison['compared_pairs'])
    before, after = [read_json(path/'local-runtime.json') for path in (baseline, candidate)]
    checks['same_workload'] = all(before[k] == after[k] for k in ('workers', 'windows', 'joins'))
    old, new = before['wall_seconds'], after['wall_seconds']
    fraction = 1 - new / old
    operations = comparison['current_run']['seed_operations']
    prior = comparison['baseline_run']['seed_operations']
    shape = {k: v for k, v in operations.items() if k.startswith('shape.')}
    coordinates = {k: v for k, v in operations.items() if k.startswith(
        ('offset_filter.', 'paired_filter.', 'trunk_pair_filter.'))}
    reduction = prior['raw_overlap.requests'] - operations.get('raw_overlap.requests', 0) - shape.get('shape.route_raw_arm_checks', 0)
    search_reduced = shape.get('shape.route_junctions_excluded_by_flanks', 0) > 0 and reduction > 0
    return dict(passed=all(checks.values()) and fraction >= target_fraction and search_reduced,
                science_checks=checks, workers=before['workers'], windows=before['windows'], joins=before['joins'],
                baseline_local_seconds=old, current_local_seconds=new, seconds_saved=old-new,
                local_wall_fraction_saved=fraction, target_fraction=target_fraction,
                search_reduced=search_reduced, baseline_raw_overlap_requests=prior['raw_overlap.requests'],
                current_shared_raw_overlap_requests=operations.get('raw_overlap.requests', 0),
                additional_direct_route_arm_checks=shape.get('shape.route_raw_arm_checks', 0),
                shape=shape, coordinates=coordinates, comparison=comparison)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    for arg in ('baseline','candidate','output'):
        parser.add_argument(arg, type=Path)
    parser.add_argument('--target-fraction', type=float, default=0.20)
    args = parser.parse_args()
    if not 0 <= args.target_fraction <= 1:
        parser.error('target fraction must be in [0, 1]')
    result = grade(args.baseline, args.candidate, args.target_fraction)
    write_json(args.output, result)
    print('science', all(result['science_checks'].values()), 'search', result['search_reduced'],
          'seconds saved', round(result['seconds_saved'], 1), 'passed', result['passed'])
    raise SystemExit(0 if result['passed'] else 1)
