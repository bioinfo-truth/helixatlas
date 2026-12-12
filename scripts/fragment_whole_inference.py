"""M4 whole-sample scheduling and bounded fragment-local inference.

No references/templates or input-ordinal evidence slices. Scheduling folds are
not biological equivalence classes. The unchanged Stage4 solver still owns
placement/phase semantics; reciprocal joins retain conditional alternatives.
"""
from collections import defaultdict
from dataclasses import asdict, dataclass
from hashlib import sha256
import signal
import sys
import threading
from time import monotonic

from pilot import reverse_complement
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_integrated_local import integrated_window
from scripts.fragment_pair_frontier import PairedFrontier
from scripts.fragment_real_fastq import admissible_seed_quality, seed_offset
from scripts.fragment_strand_shape import local_words, recognize
from scripts.fragment_strand_directions import K
from scripts.fragment_trunk_links import local_seed_offset, trunk_patches
from scripts.fragment_stage4_join import join
# Eagerly load the solver's optional implementation before work accounting.
# Import machinery and module initialization are not structural inference work.
from scripts import fragment_frontier_context, fragment_frontier_postings, fragment_registered_family
from scripts.fragment_strand_directions import direction
from scripts.fragment_track_branch import base_planes
from scripts.fragment_shared_atlas import inference_window, mark_seed_group, CatalogLimit, current_shape_atlas


@dataclass(frozen=True)
class NominationPlan:
    ordinary_modulus: int = 1
    morphology_modulus: int = 4096
    max_morphology_groups: int = 192
    max_morphology_rows: int = 10000


@dataclass(frozen=True)
class InferenceLimits:
    max_physical_rows: int = 1000000
    max_sequence_groups: int = 1024
    max_quality_groups: int = 1024
    frontier_rounds: int = 4
    window_seconds: float = 90
    max_full_alias_fallback: int = 2000
    max_structure_calls: int = 2000000


class NeighborhoodLimit(RuntimeError):
    pass


class WindowLimit(RuntimeError):
    pass


def _digest(value):
    import json
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode()).hexdigest()


def index_fingerprint(index):
    """Scientific index identity, independent of build clocks and disk address.

    Bind raw content, scientific settings and persisted index content. QC receipt
    hashes are deliberately excluded: that receipt also contains paths/timing.
    Small in-memory indexes may supply their own stable manifest fields.
    """
    manifest = getattr(index, 'manifest', index)
    def stable(value):
        if isinstance(value, dict):
            return {k: stable(v) for k, v in value.items()
                    if k not in ('path', 'paths', 'stages', 'qc_receipt')
                    and not k.endswith('_seconds') and k not in ('seconds', 'peak_rss')}
        if isinstance(value, (list, tuple)):
            return [stable(v) for v in value]
        return value
    fields = ('schema', 'inputs', 'settings', 'observation_filter', 'original_mates',
              'adapter_exact_fallback', 'retrieval', 'counts', 'files', 'implementation')
    selected = {k: manifest[k] for k in fields if k in manifest}
    return _digest(stable(selected if selected else manifest))


def _rank(value):
    return int(_digest(value)[:12], 16)


def _cfg(value):
    return GrowthConfig(**value) if isinstance(value, dict) else value


def _plan(value):
    return NominationPlan(**value) if isinstance(value, dict) else value or NominationPlan()


def _limits(value):
    result = InferenceLimits(**value) if isinstance(value, dict) else value or InferenceLimits()
    if result.frontier_rounds != 4:
        raise ValueError('the integrated solver uses exactly four frontier rounds')
    if any(isinstance(v, bool) or not isinstance(v, int) or v < 1 for v in (
            result.max_physical_rows, result.max_sequence_groups, result.max_quality_groups, result.max_structure_calls)):
        raise ValueError('row/group budgets must be positive integers')
    import math
    if not math.isfinite(result.window_seconds) or result.window_seconds <= 0:
        raise ValueError('window_seconds must be finite and positive')
    return result


def _sequences(row):
    return row.r1, row.r2


def _quality(row):
    return _digest((row.q1, row.q2))


def _valid_seed(row, cfg):
    if len(row.r1) != 150 or len(row.r2) != 150 or set(row.r1 + row.r2) - set('ACGT'):
        return False, 'outside_PE150_ACGT_scope', None
    offset = local_seed_offset(row, cfg)
    if offset is None or not cfg.minimum_insert <= 150 + offset <= cfg.maximum_insert:
        return False, 'no_admissible_seed_frame', offset
    if not admissible_seed_quality(row, cfg.overlap, True):
        return False, 'seed_quality_unresolved', offset
    return True, None, offset


def _structure(pair):
    # A shared measured word folds scheduling only. Repeated copies and private
    # contexts remain distinct candidates in the complete streamed ledger.
    words = [raw[i:i + K] for raw in (*pair, *(reverse_complement(r) for r in pair))
             for i in range(len(raw) - K + 1)]
    return 'observed38:' + (min(words) if words else _digest(pair))


def _lookup_groups(index, sequences, k, maximum):
    try:
        return list(index.lookup_groups(sequences, k=k, max_groups=maximum))
    except Exception as error:
        if type(error).__name__ == 'IndexLimit':
            raise NeighborhoodLimit(str(error)) from error
        raise


def iter_seed_tasks(index, cfg, plan=None):
    """One JSON record per sequence group, including all rejected/deferred mass.

    Every physical member is inspected for seed eligibility. No admission list
    is accumulated. Caller schedules its bounded heap by structure_key and rank.
    Morphology has a declared deterministic structural hash partition and budget;
    unexamined groups are never labelled shape-negative.
    """
    cfg, plan = _cfg(cfg), _plan(plan)
    if min(plan.ordinary_modulus, plan.morphology_modulus) < 1 or plan.max_morphology_groups < 0:
        raise ValueError('invalid nomination plan')
    examined = 0
    morphology_seen = set()
    scheduling_structure = getattr(index, 'scheduling_structure', None)
    for group in index.iter_groups():
        total = eligible = 0
        selected = None
        reasons = defaultdict(int)
        qualification = {}
        for row in index.group_rows(group):
            total += 1
            qkey = (row.q1, row.q2)
            if qkey not in qualification:
                if len(qualification) >= 8192:
                    qualification.clear()
                qualification[qkey] = _valid_seed(row, cfg)
            okay, why, offset = qualification[qkey]
            if okay:
                eligible += 1
                if selected is None or row.pair_id < selected.pair_id:
                    selected = row
            else:
                reasons[why] += 1
        pair = index.group_sequences(group)
        key = (scheduling_structure(group, pair) if scheduling_structure else _structure(pair)) if selected else 'ineligible:' + _digest(pair)
        rank = _rank(pair)
        record = dict(task_id='group:' + str(group), seed=selected.pair_id if selected else None,
            group_id=group, physical_members=total, eligible_members=eligible,
            status='eligible' if selected else 'ineligible', reason=None if selected else 'no_eligible_member',
            rejected_member_reasons=dict(reasons), strata=[], structure_key=key,
            ordinary_rank=rank, morphology_rank=rank, morphology_status='not_examined',
            morphology_scope='deterministic structure partition and finite group budget; not exhaustive shape discovery')
        if selected:
            if rank % plan.ordinary_modulus == 0:
                record['strata'].append('ordinary')
            if _rank(key) % plan.morphology_modulus:
                record['morphology_status'] = 'deferred_structure_partition'
            elif key in morphology_seen:
                record['morphology_status'] = 'deferred_structure_representative'
            elif examined >= plan.max_morphology_groups:
                record['morphology_status'] = 'deferred_morphology_budget'
            else:
                examined += 1
                morphology_seen.add(key)
                try:
                    groups = _lookup_groups(index, pair, K, plan.max_morphology_rows)
                    patch = {index.group_sequences(g): () for g in groups}
                    corridors, work = recognize(patch, local_words(pair, K), K)
                    record['morphology_status'] = 'observed_morphology' if corridors else 'examined_no_corridor'
                    record['morphology'] = dict(corridors=len(corridors), sequence_groups=len(groups), work=work)
                    if corridors:
                        record['strata'].append('morphology')
                        record['morphology_rank'] = max(0, (1 << 48) - 1 - min(len(corridors), 1000) * (1 << 36)) + rank % (1 << 36)
                except NeighborhoodLimit as error:
                    record['morphology_status'] = 'resource_unresolved'
                    record['morphology_reason'] = str(error)
        yield record


class _Pool:
    """Read each recruited sequence group once; retain bounded quality roles."""
    def __init__(self, index, seed, limits):
        self.index, self.seed, self.limits = index, seed, limits
        self.groups = {}
        self.aliases = {}
        self.rows = {seed.pair_id: seed}
        self.physical = self.quality_classes = 0
        self.id_reads = self.queries = 0
        self.query_work = []
        self.index_fingerprint = index_fingerprint(index)

    def fetch(self, sequences, k):
        self.queries += 1
        try:
            groups = _lookup_groups(self.index, sequences, k, self.limits.max_sequence_groups)
        finally:
            self.query_work.append(dict(k=k, **getattr(self.index, 'last_query_work', {})))
        if len(set(self.groups) | set(groups)) > self.limits.max_sequence_groups:
            raise NeighborhoodLimit('cumulative sequence-group budget')
        for group in groups:
            if group in self.groups:
                continue
            count = self.index.group_size(group)
            if self.physical + count > self.limits.max_physical_rows:
                raise NeighborhoodLimit('physical evidence I/O budget; no truncated solve')
            classes = {}
            catalog_provider = getattr(self.index, 'group_quality_catalog', None)
            if catalog_provider is not None:
                try:
                    catalog = catalog_provider(group, max_classes=self.limits.max_quality_groups-self.quality_classes)
                except CatalogLimit as error:
                    self.id_reads += error.read_rows
                    raise NeighborhoodLimit('quality-class budget') from error
                observed = catalog.count
                self.id_reads += observed # Logical receipt, independent of cache state.
                classes = {c.key:dict(count=c.count,representatives=list(c.representatives)) for c in catalog.classes}
            else:
                observed = 0
                for row in self.index.group_rows(group):
                    self.id_reads += 1
                    observed += 1
                    q = _quality(row)
                    if q not in classes and self.quality_classes + len(classes) >= self.limits.max_quality_groups:
                        raise NeighborhoodLimit('quality-class budget')
                    state = classes.setdefault(q, {'count': 0, 'representatives': []})
                    state['count'] += 1
                    candidates = state['representatives'] + [row]
                    state['representatives'] = sorted(candidates, key=lambda r: r.pair_id)[:2]
            if observed != count:
                raise ValueError('index group cardinality differs from physical rows')
            self.quality_classes += len(classes)
            if self.quality_classes > self.limits.max_quality_groups:
                raise NeighborhoodLimit('quality-class budget')
            self.physical += count
            self.groups[group] = classes
            for quality, state in classes.items():
                reps = list(state['representatives'])
                if self.seed.pair_id not in {r.pair_id for r in reps} and _sequences(self.seed) == self.index.group_sequences(group) and _quality(self.seed) == quality:
                    reps.append(self.seed)
                alias = dict(index_group=group, index_fingerprint=self.index_fingerprint, quality_key=quality,
                    quality_signature=[reps[0].q1, reps[0].q2], quality_class_physical_count=state['count'], physical_count=state['count'],
                    representative_ids=[r.pair_id for r in reps],
                    membership='index.group_rows(index_group), filtered by exact q1/q2 digest',
                    sequence_key=_digest(self.index.group_sequences(group)))
                for row in reps:
                    self.rows[row.pair_id] = row
                    self.aliases[row.pair_id] = alias
        return groups

    def all_rows(self):
        return {r.pair_id: r for group in self.groups for r in self.index.group_rows(group)}


def _safe_aliases(window, pool):
    candidates = {n: {(tuple(o['starts']), o['reversed']) for o in g['options']}
                  for g in window.get('candidates', []) for n in g['ids']}
    supported = {n: {(tuple(o['starts']), o['reversed']) for o in g['options']}
                 for g in window.get('supported', []) for n in g['ids']}
    aliases = {(a['index_group'], a['quality_key']): a for a in pool.aliases.values()}
    for a in aliases.values():
        if a['physical_count'] <= len(a['representative_ids']):
            continue
        ids = [n for n in a['representative_ids'] if n != pool.seed.pair_id]
        profiles = [(candidates.get(n, set()), supported.get(n, set())) for n in ids]
        if profiles and (any(p != profiles[0] for p in profiles) or any(len(v) > 1 for p in profiles for v in p)):
            return False
        if pool.seed.pair_id in a['representative_ids']:
            root = ((0, window['seed_insert'] - 150), False)
            if profiles and not profiles[0][1]:
                return False
            if any(v and v != {root} for p in profiles for v in p):
                return False
    return True


def _boundary(pool, rounds):
    return dict(complete_superset=True, definition='global exact38 seed->first->patch plus four qualified-source contiguous25 rounds',
                input_ordinal_is_not_boundary=True, sequence_groups=len(pool.groups), physical_members=pool.physical,
                quality_classes=pool.quality_classes, physical_rows_read=pool.id_reads,
                global_queries=pool.queries, frontier_rounds=rounds)


def _split_timings(value, prefix=''):
    timings = {}
    if isinstance(value, dict):
        for key in list(value):
            path = prefix + str(key)
            if key == 'seconds' or key.endswith('_seconds'):
                timings[path] = value.pop(key)
            else:
                timings.update(_split_timings(value[key], path+'.'))
    elif isinstance(value, (list, tuple)):
        for i,item in enumerate(value):timings.update(_split_timings(item,prefix+str(i)+'.'))
    return timings


def _alarm(*_):
    raise WindowLimit('whole local task wall time')


@inference_window
def infer_seed(index, seed_id, cfg, limits=None):
    """Solve one seed; all incomplete retrievals are explicit non-solutions."""
    cfg, limits = _cfg(cfg), _limits(limits)
    seed = index.get(seed_id)
    mark_seed_group(_sequences(seed))
    valid, reason, offset = _valid_seed(seed, cfg)
    if not valid:
        return dict(seed=seed_id, status='ineligible', reason=reason, window=None, molecules=[], work={})
    if threading.current_thread() is not threading.main_thread():
        raise ValueError('call infer_seed in a process main thread so the wall bound is enforceable')
    started = monotonic()
    # These pure memo tables otherwise retain previous tasks' observations and
    # change measured structural calls between a cold and a warm process.
    direction.cache_clear()
    base_planes.cache_clear()
    pool = _Pool(index, seed, limits)
    stages = []
    retrieval_complete = False
    structure_calls = [0]
    counted_code = {}
    counted_code_objects = [] # Keep identities alive while using cheap id keys.
    shape_atlas = current_shape_atlas()
    def charge_skipped(count):
        structure_calls[0] += count
        if structure_calls[0] > limits.max_structure_calls:
            structure_calls[0] = limits.max_structure_calls + 1
            raise NeighborhoodLimit('deterministic structural Python-call budget')
    def kernel(function, *args, **kwargs):
        previous = sys.getprofile()
        def profile(frame, event, arg):
            if event != 'call':
                return
            code = frame.f_code
            code_id = id(code)
            counted = counted_code.get(code_id)
            # Dataclass comparison helpers use <string> code and sorting can
            # invoke them a hash-order-dependent number of times. They do not
            # represent distinct placement/proof work. Neither do generator
            # resumptions or library/import implementation calls.
            if counted is None:
                module = frame.f_globals.get('__name__', '')
                counted = (not code.co_name.startswith('<') and not code.co_filename.startswith('<')
                           and module not in ('scripts.fragment_shared_atlas','scripts.fragment_coordinate_filter',
                                              'scripts.fragment_route_shape')
                           and code is not charge_skipped.__code__
                           and (module.startswith('scripts.fragment_') or module.startswith('helixatlas_path.') or module == 'pilot'))
                counted_code[code_id] = counted
                counted_code_objects.append(code)
            if counted:
                structure_calls[0] += 1
                if structure_calls[0] > limits.max_structure_calls:
                    raise NeighborhoodLimit('deterministic structural Python-call budget')
        if shape_atlas is not None:
            shape_atlas.shape_logical_charge = charge_skipped
        sys.setprofile(profile)
        try:
            return function(*args, **kwargs)
        finally:
            sys.setprofile(previous)
            if shape_atlas is not None:
                shape_atlas.shape_logical_charge = None
    old_handler = signal.signal(signal.SIGALRM, _alarm)
    old_timer = signal.setitimer(signal.ITIMER_REAL, limits.window_seconds)
    try:
        first_groups = pool.fetch(_sequences(seed), K)
        first_sequences = [raw for g in first_groups for raw in index.group_sequences(g)]
        pool.fetch(first_sequences, K)
        sources = list(_sequences(seed))
        for round_no in range(1, 5):
            pool.fetch(sources, 25)
            graph = PairedFrontier(seed, offset, pool.rows.values(), cfg)
            frontier = kernel(graph.extend, ('contiguous',), rounds=round_no)
            sources = sorted({graph.oriented(w.group, w.reversed)[w.mate] for w in frontier.unambiguous_walks()})
            for trace in frontier.rounds:
                trace.pop('seconds', None)
            stages.append(dict(round=round_no, physical_members=pool.physical, sequence_groups=len(pool.groups),
                               eligible_source_sequences=len(sources), frontier=frontier.rounds))
        boundary = _boundary(pool, stages)
        retrieval_complete = True
        first, patch, _ = kernel(trunk_patches, {seed_id: _sequences(seed)}, pool.rows.values())
        window = kernel(integrated_window, seed, first[seed_id], patch[seed_id], pool.rows, cfg)
        # A single common candidate placement is required before alias lifting.
        # Different physical members must never silently select different copies.
        ambiguous = not _safe_aliases(window, pool)
        if ambiguous and pool.physical > len(pool.rows):
            if pool.physical > limits.max_full_alias_fallback:
                raise NeighborhoodLimit('multi-placement aliases require full physical-owner inference')
            rows = pool.all_rows()
            pool.id_reads += len(rows)
            for a in pool.aliases.values():
                a['representative_ids'] = sorted(n for n,r in rows.items() if _quality(r)==a['quality_key'] and _digest(_sequences(r))==a['sequence_key'])
            pool.rows = rows
            first, patch, _ = kernel(trunk_patches, {seed_id: _sequences(seed)}, rows.values())
            window = kernel(integrated_window, seed, first[seed_id], patch[seed_id], rows, cfg)
            representation = 'full_physical_rows'
        else:
            representation = 'unique_placement_sequence_quality_aliases'
        timings = _split_timings(window)
        timings['total_seconds'] = monotonic()-started
        aliases = list({(a['index_group'], a['quality_key']): a for a in pool.aliases.values()}.values())
        physical_counts, role_memberships = _annotate_window(window, aliases, pool.rows)
        return dict(seed=seed_id, status=window['status'], window=window, molecules=aliases,
            evidence_boundary=boundary, representation=representation, timings=timings, physical_counts=physical_counts, role_memberships=role_memberships,
            work=dict( global_queries=pool.queries, physical_rows_read=pool.id_reads,
                physical_members=pool.physical, sequence_groups=len(pool.groups), quality_classes=pool.quality_classes,
                inference_role_rows=len(pool.rows), structural_function_calls=structure_calls[0], path_transitions=window.get('work', 0),
                paired_proof_operations=window.get('fragment_evidence', {}).get('work', {}).get('paired_proof_operations'),
                index_queries=pool.query_work,
                stages=stages))
    except (NeighborhoodLimit, WindowLimit) as error:
        status = 'operational_unfinished' if isinstance(error, WindowLimit) else 'resource_unresolved'
        return dict(seed=seed_id, status=status, reason=str(error), window=None,
            molecules=list({(a['index_group'], a['quality_key']): a for a in pool.aliases.values()}.values()),
            resource_stage='local_inference' if retrieval_complete else 'global_neighborhood',
            evidence_boundary=dict(complete_superset=retrieval_complete, sequence_groups=len(pool.groups), physical_members=pool.physical),
            diagnostic_only=isinstance(error, WindowLimit), timings={'total_seconds':monotonic()-started},
            work=dict(global_queries=pool.queries, physical_rows_read=pool.id_reads,
                      index_queries=pool.query_work, structural_function_calls=structure_calls[0]))
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old_handler)
        if old_timer[0] > 0:
            signal.setitimer(signal.ITIMER_REAL, max(.001, old_timer[0]-(monotonic()-started)), old_timer[1])


def suggest_neighbors(index, task, cfg):
    """Ordinary measured neighbors; does not infer or slice another seed's pool."""
    cfg = _cfg(cfg)
    window = task.get('window')
    if not window:
        return []
    supported = {n for g in window.get('supported', []) for n in g['ids']}
    proposals = {}
    for g in window.get('candidates', []):
        for name in g['ids']:
            if name == task['seed']:
                continue
            row = index.get(name)
            valid, _, offset = _valid_seed(row, cfg)
            if not valid:
                continue
            for pose in g['options']:
                if pose['starts'][1]-pose['starts'][0] == offset and 0 < abs(pose['starts'][0]) <= 150:
                    kind = 'supported' if name in supported else 'candidate_only'
                    rank = (abs(abs(pose['starts'][0])-20), name)
                    if kind not in proposals or rank < proposals[kind][0]:
                        proposals[kind] = rank, dict(seed=name, kind=kind, rank=rank[0], source_seed=task['seed'])
    return [proposals[k][1] for k in sorted(proposals)]


def _with_requested_alias(index, task, requested):
    """Expose just the other queried seed, leaving full membership disk-backed."""
    import copy
    window = copy.deepcopy(task['window'])
    present = {n for g in window.get('supported', []) for n in g['ids']} | {window['seed']}
    if requested in present:
        return window
    if task.get('representation') == 'full_physical_rows':
        return window
    row = index.get(requested)
    quality, sequence = _quality(row), _digest(_sequences(row))
    alias = next((a for a in task['molecules'] if a['quality_key'] == quality and a['sequence_key'] == sequence), None)
    if alias is None:
        return window
    representatives = set(alias['representative_ids'])
    support = [g for g in window['supported'] if representatives & set(g['ids'])]
    options = {tuple(o['starts']) + (o['reversed'],) for g in support for o in g['options']}
    if len(options) != 1:
        return window
    g = support[0]
    g['ids'].append(requested)
    ref = next(n for n in g['ids'] if n in representatives)
    for explanation in window['explanations']:
        choices = dict(explanation['placements'])
        if ref in choices:
            explanation['placements'].append((requested, choices[ref]))
    return window


@inference_window
def infer_pair(index, left_task, right_task, cfg):
    """Return the direct Stage4 join dict, plus explicit alias membership metadata."""
    cfg = _cfg(cfg)
    if not left_task.get('window') or not right_task.get('window'):
        return dict(seeds=[left_task['seed'], right_task['seed']], status='local_incomplete', frames=[], allocations=[],
                    local_status=[left_task['status'], right_task['status']])
    left = _with_requested_alias(index, left_task, right_task['seed'])
    right = _with_requested_alias(index, right_task, left_task['seed'])
    names = {w['seed'] for w in (left, right)}
    for w in (left, right):
        names.update(n for g in w['candidates'] for n in g['ids'])
        names.update(n for g in w['supported'] for n in g['ids'])
    rows = {n: index.get(n) for n in names}
    result = join(left, right, rows, overlap=cfg.overlap, require_reciprocal_seed_placements=True)
    result['physical_membership'] = dict(left=left_task['molecules'], right=right_task['molecules'])
    _annotate_pair(result, left_task.get('role_memberships', {}), right_task.get('role_memberships', {}))
    result['molecule_ids_are_roles'] = any(a['physical_count'] > len(a['representative_ids'])
        for task in (left_task, right_task) for a in task['molecules'])
    result['scientific_scope'] = 'conditional local placements/paths; copy/genome origin unresolved; no genome presence call'
    return result


def _subset(a, included=None, excluded=None):
    result = dict(a)
    total = a.get('quality_class_physical_count', a['physical_count'])
    result['quality_class_physical_count'] = total
    result.pop('included_ids', None)
    result.pop('excluded_ids', None)
    if included is not None:
        result['included_ids'] = sorted(set(included))
        result['physical_count'] = len(result['included_ids'])
        result['representative_ids'] = [n for n in a['representative_ids'] if n in result['included_ids']]
    else:
        excluded = set(excluded or ())
        result['excluded_ids'] = sorted(excluded)
        result['physical_count'] = total-len(excluded)
        result['representative_ids'] = [n for n in a['representative_ids'] if n not in excluded]
    return result


def merge_memberships(memberships):
    """Union exact group/quality partitions and finite physical-ID exceptions."""
    unique = {}
    for a in memberships:
        key = a['index_fingerprint'], a['index_group'], a['quality_key']
        if key not in unique:
            unique[key] = dict(a)
            continue
        old = unique[key]
        if (old.get('quality_class_physical_count', old['physical_count']) !=
                a.get('quality_class_physical_count', a['physical_count']) or old['quality_signature'] != a['quality_signature']):
            raise ValueError('inconsistent physical membership')
        reps = sorted(set(old['representative_ids']) | set(a['representative_ids']))
        x, y = old.get('included_ids'), a.get('included_ids')
        if x is not None and y is not None:
            merged = _subset(old, included=set(x)|set(y))
        elif x is not None:
            merged = _subset(old, excluded=set(a.get('excluded_ids',()))-set(x))
        elif y is not None:
            merged = _subset(old, excluded=set(old.get('excluded_ids',()))-set(y))
        else:
            merged = _subset(old, excluded=set(old.get('excluded_ids',())) & set(a.get('excluded_ids',())))
        merged['representative_ids'] = reps
        unique[key] = merged
    return [unique[k] for k in sorted(unique)]


def iter_physical_ids(index, memberships):
    """Stream actual physical IDs once. No all-library set is materialized."""
    if isinstance(memberships, dict):
        memberships = [memberships]
    fingerprint = index_fingerprint(index)
    for a in merge_memberships(memberships):
        if a['index_fingerprint'] != fingerprint:
            raise ValueError('membership belongs to another index')
        count = 0
        for row in index.group_rows(a['index_group']):
            if ([row.q1, row.q2] == a['quality_signature'] and row.pair_id not in a.get('excluded_ids', ())
                    and ('included_ids' not in a or row.pair_id in a['included_ids'])):
                count += 1
                yield row.pair_id
        if count != a['physical_count']:
            raise ValueError('physical membership cardinality changed')


def _annotate_window(window, aliases, rows):
    from scripts.fragment_crossing_context import footprint
    supported = {n: g['options'] for g in window.get('supported', []) for n in g['ids']}
    supported[window['seed']] = [{'starts': (0, window['seed_insert']-150), 'reversed': False}]
    candidate_ids = {n for g in window.get('candidates', []) for n in g['ids']}
    physical_supported = physical_candidates = 0
    contributions, role_memberships = [], {}
    for a in aliases:
        representatives = a['representative_ids']
        selected = [n for n in representatives if n in supported]
        if a['physical_count'] <= len(representatives):
            physical_candidates += len(set(representatives) & candidate_ids)
            physical_supported += len(selected)
            for n in selected:
                contributions.append((n,1))
                role_memberships[n] = _subset(a,included=[n])
        else:
            # _safe_aliases has certified identical nonseed profiles and checked
            # the seed singleton against those profiles before this bulk lift.
            if selected:
                physical_supported += a['physical_count']
                contributions.append((selected[0],a['physical_count']))
                for n in selected:role_memberships[n] = a
            if set(representatives) & candidate_ids:
                physical_candidates += a['physical_count'] - int(window['seed'] in representatives)
    for site in window.get('allele_support', []):
        counts = defaultdict(int)
        for representative, count in contributions:
            if len(supported[representative]) != 1:continue
            o = supported[representative][0]
            calls = footprint(rows[representative], o['starts'], o['reversed'])
            if site['site'] in calls:counts[calls[site['site']][0]] += count
        site['fixed_role_molecules'] = site['fixed_physical_molecules']
        site['fixed_physical_molecules'] = dict(sorted(counts.items()))
    window['id_representation'] = 'representative actual physical IDs plus exact disk-backed membership'
    window['role_id_fields'] = ['supported[].ids', 'candidates[].ids', 'explanations[].placements', 'fragment_evidence', 'symbolic_covers']
    window['physical_counts'] = dict(supported=physical_supported, candidates_excluding_seed=physical_candidates)
    return window['physical_counts'], role_memberships


def _annotate_pair(result, left_memberships, right_memberships):
    by_id = defaultdict(list)
    for table in (left_memberships,right_memberships):
        for name,membership in table.items():by_id[name].append(membership)
    for allocation in result.get('allocations', []):
        owners = merge_memberships(a for n in allocation['owners'] for a in by_id[n])
        allocation['owner_role_count'] = len(allocation['owners'])
        allocation['physical_owners'] = owners
        allocation['physical_owner_count'] = sum(a['physical_count'] for a in owners)
        for phase in allocation.get('phases', []):
            bridges = merge_memberships(a for n in phase['bridge_ids'] for a in by_id[n])
            phase['bridge_role_ids'] = list(phase['bridge_ids'])
            phase['physical_bridges'] = bridges
            phase['physical_bridge_count'] = sum(a['physical_count'] for a in bridges)
            phase['id_representation'] = 'bridge_ids/contradicted_by contain roles; physical_bridges is the exact molecule set'
