"""Bounded, content-exact reuse of observed paths across local windows.

This stores no window answers, seed placements, owner decisions or thresholds.
Every request still passes through its caller's logical search and budget. Only
immutable projection/verification facts are shared; IDs and alternative layouts
remain with each original observation graph. No reference or assembled template.
"""
from collections import Counter, OrderedDict
from contextlib import contextmanager
from contextvars import ContextVar
from copy import deepcopy
from dataclasses import dataclass, fields, is_dataclass
from functools import wraps
from hashlib import sha256
import sys
import json


_ACTIVE = ContextVar('fragment_shared_atlas', default=None)
_WINDOW = ContextVar('fragment_shared_atlas_window', default=None)
_SEED_GROUP = ContextVar('fragment_shared_atlas_seed_group', default=None)


def current_shape_atlas():
    atlas = _ACTIVE.get()
    return atlas if atlas is not None and atlas.shape_pruning else None


class CatalogLimit(RuntimeError):
    def __init__(self,read_rows):
        super().__init__('complete quality catalog exceeds this window budget')
        self.read_rows=read_rows


@dataclass(frozen=True)
class QualityClass:
    key: str
    count: int
    representatives: tuple
    first_row: int


@dataclass(frozen=True)
class QualityCatalog:
    count: int
    classes: tuple[QualityClass,...]


def _size(value):
    """Conservative retained-size charge; shared subobjects may be counted twice."""
    total = sys.getsizeof(value)
    if isinstance(value, dict):
        total += sum(_size(k)+_size(v) for k,v in value.items())
    elif isinstance(value, (tuple,list,set,frozenset)):
        total += sum(_size(v) for v in value)
    elif is_dataclass(value):
        total += sum(_size(getattr(value,f.name)) for f in fields(value))
    return total


class SharedAtlas:
    """Transparent index proxy with a byte/entry bounded LRU of exact facts.

    ``with atlas.activate(): infer_seed(atlas, seed, cfg)`` activates hooks in
    frontier/trunk. ``enabled=False`` is the same permanent worker without reuse.
    The wrapped index is owned by the caller and is never closed by this proxy.
    Diagnostics are available through snapshot()/delta(); they are deliberately
    absent from window scientific JSON, whose logical work remains unchanged.
    An instance is intended for one sequential long-lived worker, not threads.
    """
    def __init__(self,index,*,max_bytes=64*1024**2,max_entries=100000,enabled=True,shape_pruning=False):
        if type(max_bytes) is not int or max_bytes<0 or type(max_entries) is not int or max_entries<0:
            raise ValueError('cache bounds must be nonnegative integers')
        self.index=index
        self.shape_pruning = shape_pruning
        self.shape_logical_charge = None
        self.route_shape = None
        self.max_bytes,self.max_entries,self.enabled=max_bytes,max_entries,bool(enabled)
        self._cache=OrderedDict()
        self._bytes=0
        self._counts=Counter()
        self._metric_keys={}
        self.last_query_work={}

    def __getattr__(self,name): return getattr(self.index,name)

    def record_work(self, name, count):
        self._counts[name] += count
    def __len__(self): return len(self.index)

    @contextmanager
    def activate(self):
        token=_ACTIVE.set(self)
        try: yield self
        finally: _ACTIVE.reset(token)

    def __enter__(self):
        self._activation=self.activate()
        return self._activation.__enter__()

    def __exit__(self,*args): return self._activation.__exit__(*args)

    @contextmanager
    def window(self,label):
        token=_WINDOW.set(sha256(str(label).encode()).digest())
        group_token=_SEED_GROUP.set(None)
        self._counts['windows_entered']+=1
        try: yield self
        finally:
            _SEED_GROUP.reset(group_token)
            _WINDOW.reset(token)

    def reuse(self,kind,key,compute,*,cross_content=False):
        keys=self._metric_keys.get(kind)
        if keys is None:
            keys={name:kind+'.'+name for name in ('requests','hits','executions','cross_window_hits',
                  'same_window_hits','cross_seed_group_hits','cross_content_hits','precomputed_hits',
                  'unscoped_hits','oversize_not_retained')}
            self._metric_keys[kind]=keys
        counts=self._counts
        counts[keys['requests']]+=1
        compound=(kind,key)
        window=_WINDOW.get()
        group=_SEED_GROUP.get()
        entry=self._cache.get(compound) if self.enabled else None
        if entry is not None:
            value,charge,last_window,last_group=entry
            self._cache.move_to_end(compound)
            if last_window!=window or last_group!=group:
                self._cache[compound]=(value,charge,window,group)
            counts[keys['hits']]+=1
            scope=('unscoped_hits' if window is None else 'precomputed_hits' if last_window is None
                   else 'cross_window_hits' if window!=last_window else 'same_window_hits')
            counts[keys[scope]]+=1
            if group is not None and last_group is not None and group!=last_group:
                counts[keys['cross_seed_group_hits']]+=1
            if cross_content:counts[keys['cross_content_hits']]+=1
            return value
        counts[keys['executions']]+=1
        value=compute() # Exceptions and incomplete retrievals never enter cache.
        if not self.enabled:return value
        # Fixed-size diagnostic identities make later hit metadata bounded too.
        if kind in ('raw_overlap','paired_overlap','paired_geometry'):
            # Scalar facts dominate request count. Charge conservative known
            # key shapes directly instead of recursively walking every bool.
            charge=2048+sum(2*len(v) if isinstance(v,str) else 64*len(v) if isinstance(v,tuple) else 64 for v in key)
        elif kind in ('source_projection','trunk_projection'):
            width=len(value[0][1]) if kind=='source_projection' and value else len(value[0]) if value else 0
            charge=2048+2*len(key[0])+len(value)*(2*width+192)
        else:
            charge=_size(compound)+_size(value)+max(65,_size(window))+max(65,_size(group))+512
        if charge>self.max_bytes or not self.max_entries:
            counts[keys['oversize_not_retained']]+=1
            return value
        while self._cache and (self._bytes+charge>self.max_bytes or len(self._cache)>=self.max_entries):
            _,(_,old_charge,_,_)=self._cache.popitem(last=False)
            self._bytes-=old_charge;self._counts['evictions']+=1
        self._cache[compound]=(value,charge,window,group);self._bytes+=charge
        self._counts['peak_charged_bytes']=max(self._counts['peak_charged_bytes'],self._bytes)
        return value

    def snapshot(self):
        return dict(counters=dict(sorted(self._counts.items())),cache_entries=len(self._cache),
                    charged_bytes=self._bytes,max_bytes=self.max_bytes,max_entries=self.max_entries,
                    enabled=self.enabled)

    def metrics(self): return self.snapshot()

    def delta(self,before):
        now=self.snapshot();prior=before.get('counters',{})
        return dict(counters={k:v-prior.get(k,0) for k,v in now['counters'].items()},
                    cache_entries=now['cache_entries'],charged_bytes=now['charged_bytes'])

    def clear(self):
        self._cache.clear();self._bytes=0

    def get(self,pair_id):
        self._counts['physical_gets']+=1
        return self.index.get(pair_id)

    def group_rows(self,group):
        self._counts['physical_group_scans']+=1
        for row in self.index.group_rows(group):
            self._counts['physical_rows_read']+=1
            yield row

    def group_sequences(self,group):
        return self.reuse('group_sequence',group,lambda: self.index.group_sequences(group))

    def group_quality_catalog(self,group,*,max_classes):
        """A complete identity/Q directory, not a seed-dependent layout decision.

        A warm directory replays the original first over-budget row exactly.
        An incomplete cold scan is never stored. Every ID remains recoverable
        through index.group_rows(group) plus the exact representative Q strings.
        """
        def compute():
            classes={};quality_keys={};observed=0
            for row in self.group_rows(group):
                observed+=1
                qpair=(row.q1,row.q2)
                q=quality_keys.get(qpair)
                if q is None:
                    q=sha256(json.dumps(qpair,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode()).hexdigest()
                    quality_keys[qpair]=q
                if q not in classes:
                    if len(classes)>=max_classes:raise CatalogLimit(observed)
                    classes[q]=[0,[],observed]
                state=classes[q];state[0]+=1;reps=state[1]
                if len(reps)<2:
                    reps.append(row);reps.sort(key=lambda r:r.pair_id)
                elif row.pair_id<reps[-1].pair_id:
                    reps[-1]=row;reps.sort(key=lambda r:r.pair_id)
            if observed!=self.index.group_size(group):raise ValueError('index group cardinality differs from physical rows')
            return QualityCatalog(observed,tuple(QualityClass(q,n,tuple(reps),first) for q,(n,reps,first) in classes.items()))
        catalog=self.reuse('quality_catalog',group,compute)
        if len(catalog.classes)>max_classes:raise CatalogLimit(catalog.classes[max_classes].first_row)
        return catalog

    def _lookup(self,method,sequences,kwargs):
        if type(kwargs['k']) is not int or kwargs['k']<25:
            raise ValueError('k must be an integer >= 25')
        for name in ('max_groups','max_rows'):
            v=kwargs.get(name)
            if v is not None and (type(v) is not int or not 0<=v<=2**64-1):
                raise ValueError('invalid global limit')
        if isinstance(sequences,str):sequences=(sequences,)
        sequences=tuple(sorted(set(sequences)))
        # bool/float compare equal to some ints in Python; invalid API inputs
        # must not accidentally hit a previous valid numeric request.
        key=(sequences,tuple(sorted((k,type(v).__name__,v) for k,v in kwargs.items())))
        def compute():
            try:
                result=getattr(self.index,method)(sequences,**kwargs)
            finally:
                # Even failed native retrievals have an explicit incomplete
                # work receipt. Never replay a previous successful query here.
                self.last_query_work=deepcopy(getattr(self.index,'last_query_work',{}))
            return tuple(result),deepcopy(self.last_query_work)
        result,work=self.reuse('index_'+method,key,compute)
        # Replay the original logical postings charge. Actual I/O avoided is
        # counted only in atlas diagnostics, never in the search budget.
        self.last_query_work=deepcopy(work)
        return list(result)

    def lookup_groups(self,sequences,*,k=25,max_groups=None):
        return self._lookup('lookup_groups',sequences,dict(k=k,max_groups=max_groups))

    def lookup_ids(self,sequences,*,k=25,max_rows=None):
        return self._lookup('lookup_ids',sequences,dict(k=k,max_rows=max_rows))

    def lookup(self,sequences,*,k=25,max_rows=None):
        return self._lookup('lookup',sequences,dict(k=k,max_rows=max_rows))


def reuse(kind,key,compute,*,cross_content=False):
    atlas=_ACTIVE.get()
    return compute() if atlas is None else atlas.reuse(kind,key,compute,cross_content=cross_content)


def mark_seed_group(pair):
    """A sequence-group scope for diagnostics, never an ownership inference."""
    if _ACTIVE.get() is not None:_SEED_GROUP.set(sha256(repr(tuple(pair)).encode()).digest())


def agrees(reference,shifted,offset,minimum):
    from scripts.dynamic_local_deconvolution import agrees as original
    return reuse('raw_overlap',(reference,shifted,offset,minimum),
                 lambda:original(reference,shifted,offset,minimum),cross_content=reference!=shifted)


def paired_agrees(reference,shifted,span,minimum=0):
    """Exact mate compatibility at an explicitly supplied oriented paired span.

    The caller still checks its own insert interval and source/layout identity;
    caching this fact never certifies a molecule placement or unseen bridge.
    """
    from scripts.dynamic_local_deconvolution import agrees as original
    return reuse('paired_overlap',(reference,shifted,span,minimum),
                 lambda:original(reference,shifted,span,minimum),cross_content=reference!=shifted)


def directed_tangent(word,flank,left,views,triple,reach,word_width,view_fingerprint):
    """Reuse the exact legacy ordered trajectory projection, not its decision.

    Cache immutable float tuples and return fresh arrays; a consumer cannot
    mutate the cached projection. The caller's existing within-window lru and
    compare operation, including all unresolved/branch outcomes, remain intact.
    """
    import numpy as np
    def compute():
        raw=flank+word if left else word+flank
        delta=np.zeros(64);slope=np.zeros(64);k=word_width
        for step in range(1,reach+1):
            if left:
                pos=reach-step
                gained,lost=raw[pos:pos+3],raw[pos+k-2:pos+k+1]
            else:
                pos=step-1
                lost,gained=raw[pos:pos+3],raw[pos+k-2:pos+k+1]
            delta[triple[gained]]+=1;delta[triple[lost]]-=1
            slope+=step*delta
        result=[]
        for projection in views:
            vector=slope@projection;norm=np.linalg.norm(vector)
            result.append(tuple(vector/norm) if norm else None)
        return tuple(result)
    vectors=reuse('directed_tangent',(word,flank,left,reach,word_width,view_fingerprint),compute)
    return tuple(np.array(v) if v is not None else None for v in vectors)


def inference_window(function):
    @wraps(function)
    def wrapped(*args,**kwargs):
        atlas=_ACTIVE.get()
        if atlas is None:return function(*args,**kwargs)
        if function.__name__=='infer_seed':
            label='seed:'+str(args[1] if len(args)>1 else kwargs['seed_id'])
        else:
            left=args[1] if len(args)>1 else kwargs['left_task']
            right=args[2] if len(args)>2 else kwargs['right_task']
            label='pair:'+repr((left['seed'],right['seed']))
        with atlas.window(label):return function(*args,**kwargs)
    return wrapped
