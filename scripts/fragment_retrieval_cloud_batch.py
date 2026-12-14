"""Run fragment-local cloud retrieval on a frozen whole-library seed enrollment."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing
from pathlib import Path
import signal
from shutil import copy2
import tempfile
from time import monotonic

from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_whole_index import WholeIndex
from scripts.fragment_whole_runstate import digest, fingerprint, pack, read_json, source_receipt, write_json


def cloud_sources():
    snapshot = source_receipt(extra_sources=('scripts/fragment_retrieval_cloud_batch.py',
                                             'scripts/fragment_retrieval_cloud.py',
                                             'scripts/fragment_retrieval_mate_masks.py'))
    native = 'scripts/fragment_retrieval_mate_masks.cpp'
    snapshot['files'][native] = digest(Path(__file__).resolve().parents[1]/native)
    return snapshot


def freeze_sources(destination):
    repo = Path(__file__).resolve().parents[1]
    snapshot = cloud_sources()
    destination.mkdir(parents=True, exist_ok=False)
    for name, expected in snapshot['files'].items():
        target = destination/name
        target.parent.mkdir(parents=True, exist_ok=True)
        copy2(repo/name, target)
        if digest(target) != expected:
            raise ValueError(f'Source changed while freezing {name}')
    write_json(destination/'implementation.json',snapshot)


def previous_enrollment(root):
    """Reuse the complete automatically nominated roster without reading window outcomes."""
    report_path = root/'report.json'
    report_hash = digest(report_path)
    state = read_json(root.parent/'batch-state.json')
    matches = [r for r in state['complete'] if r['sample'] == root.name]
    if state['status'] != 'complete' or len(matches) != 1 or matches[0]['report_sha256'] != report_hash:
        raise ValueError('Unsealed whole-library enrollment')
    report = read_json(report_path)
    binding = read_json(root/'run.json')['binding']
    index = Path(binding['sample'].get('index_dir',root/'index_store')).resolve()
    return dict(sample=report['sample'], geometry=report['geometry'], index=str(index),
                index_manifest_sha256=digest(index/'manifest.json'), windows=sorted(report['windows']),
                primary=sorted(report['enrollment']['scheduled']), report_sha256=report_hash,
                input_sha256=report['input_sha256'], calibration_sha256=report['calibration_sha256'])


def open_worker(path, geometry, seconds, use_flanks, use_partition):
    global library, config, timeout, flank_evidence, mate_partition
    library = WholeIndex(path)
    config = GrowthConfig(**geometry)
    timeout = seconds
    flank_evidence, mate_partition = use_flanks, use_partition


class WindowTimeout(Exception):
    pass


def alarm_handler(*_):
    raise WindowTimeout()


def run_window(seed, folder):
    from scripts.fragment_retrieval_cloud import run_cloud
    from scripts.fragment_retrieval_flank_evidence import annotate_flanks

    started = monotonic()
    signal.signal(signal.SIGALRM, alarm_handler)
    signal.setitimer(signal.ITIMER_REAL, timeout)
    try:
        output = run_cloud(library, seed, config, mate_partition=True) if mate_partition else run_cloud(library,seed,config)
        if flank_evidence:
            annotate_flanks(output, max_pair_checks=config.budget)
    except WindowTimeout:
        output = dict(seed=seed, status='resource_unresolved', reason='window_wall',
                      scope='Unfinished local search; no certified output.')
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
    key = fingerprint(seed)
    with tempfile.TemporaryDirectory(dir=folder, prefix='.pending-') as scratch:
        temp = Path(scratch)/'science.json.gz'
        pack(temp, output)
        sha = digest(temp)
        temp.replace(folder/(key+'.json.gz'))
    return dict(seed=seed, artifact=key+'.json.gz', sha256=sha, status=output['status'],
                seconds=monotonic()-started)


def batch(plan_path, output, *, workers=2, seconds=90., flanks=False, partition=False):
    if workers < 1 or seconds <= 0:
        raise ValueError('workers and window time must be positive')
    plan = read_json(plan_path)
    seeds = plan['windows']
    if not seeds or len(set(seeds)) != len(seeds) or not set(plan['primary']) <= set(seeds):
        raise ValueError('Incomplete or ambiguous enrollment')
    runtime_path = Path(__file__).resolve().parents[1]/'implementation.json'
    implementation = read_json(runtime_path) if runtime_path.exists() else cloud_sources()
    for name, expected in implementation['files'].items():
        if digest(runtime_path.parent/name) != expected:
            raise ValueError(f'Changed frozen source: {name}')
    index_identity = digest(Path(plan['index'])/'manifest.json')
    if index_identity != plan['index_manifest_sha256']:
        raise ValueError('Index manifest changed after enrollment')
    with WholeIndex(plan['index']) as index:
        if [item['sha256'] for item in index.manifest['inputs']] != plan['input_sha256']:
            raise ValueError('Index and enrollment have different input mates')
    output.mkdir(parents=True,exist_ok=False)
    folder = output/'windows'
    folder.mkdir()
    binding = dict(plan_sha256=digest(plan_path), index_manifest_sha256=index_identity,
                   implementation_sha256=fingerprint(implementation), workers=workers,
                   window_seconds=seconds, flank_evidence=flanks, mate_partition=partition, enrollment=plan)
    write_json(output/'binding.json',binding)
    write_json(output/'implementation.json',implementation)
    start = monotonic()
    results = {}
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn'),
                             initializer=open_worker, initargs=(plan['index'],plan['geometry'],seconds,flanks,partition)) as pool:
        tasks = {pool.submit(run_window,seed,folder):seed for seed in seeds}
        for future in as_completed(tasks):
            row=future.result()
            if row['seed'] != tasks[future]:
                raise RuntimeError('Worker returned the wrong seed')
            results[row['seed']]=row
            write_json(output/'progress.json',dict(completed=len(results), total=len(seeds),
                                                   seconds=monotonic()-start))
    report = dict(sample=plan['sample'], binding_sha256=digest(output/'binding.json'),
                  primary=len(plan['primary']), all_windows=len(seeds),
                  wall_seconds=monotonic()-start, windows=results)
    for name, expected in implementation['files'].items():
        if digest(runtime_path.parent/name) != expected:
            raise ValueError(f'Source changed during the batch: {name}')
    write_json(output/'report.json',report)
    write_json(output/'seal.json',dict(status='complete',report_sha256=digest(output/'report.json')))
    return report


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('enrollment', type=Path, nargs='?')
    parser.add_argument('output', type=Path, nargs='?')
    parser.add_argument('--freeze', type=Path, metavar='DIRECTORY')
    parser.add_argument('--enroll-from', type=Path, metavar='SEALED_SAMPLE',
                        help='Export the original primary and neighbor seed IDs to the positional JSON file')
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--seconds', type=float, default=90.)
    parser.add_argument('--flanks', action='store_true', help='Check raw words on both sides of a conditional branch')
    parser.add_argument('--partition', action='store_true', help='Partition exact word matches by measured mate')
    args=parser.parse_args()
    if args.freeze is not None:
        if args.enrollment is not None or args.output is not None or args.enroll_from is not None:
            parser.error('Provide a separate directory for the frozen sources')
        freeze_sources(args.freeze)
        raise SystemExit()
    if args.enroll_from is not None:
        if args.enrollment is None or args.output is not None or args.enrollment.exists():
            parser.error('Provide one unused output JSON path')
        write_json(args.enrollment,previous_enrollment(args.enroll_from))
        raise SystemExit()
    if args.enrollment is None or args.output is None:
        parser.error('Provide both the enrollment and output directory')
    result=batch(args.enrollment,args.output,workers=args.workers,seconds=args.seconds,
                 flanks=args.flanks,partition=args.partition)
    print(result['all_windows'],round(result['wall_seconds'],2),flush=True)
