"""Lossless directed coordinate filters for literal overlap and paired points.

These are necessary-condition filters, not presence or origin decisions. Every
retained point still enters the original raw, owner and phase verification.
Unknown/unsequenced relationships gain no new constraint. Unsupported/oversize
point clouds fall back to the complete original Cartesian search.
"""
from bisect import bisect_left,bisect_right

from scripts.fragment_shared_atlas import current_shape_atlas


def boundary_offset_cloud(reference,shifted,minimum):
    """All directed anchor differences that can have an exact overlap >= minimum.

    At the first common base either reference starts, or shifted starts. Thus a
    qualifying overlap must contain one of the two measured prefix words. All
    occurrences, including repeat copies and negative offsets, are retained.
    Nonpositive minima preserve the original complete domain (including gaps).
    """
    low,high=minimum-len(shifted),len(reference)-minimum
    if minimum<=0:return tuple(range(low,high+1))
    if minimum>min(len(reference),len(shifted)):return ()
    result=[]
    at=reference.find(shifted[:minimum])
    while at>=0:
        result.append(at)
        at=reference.find(shifted[:minimum],at+1)
    at=shifted.find(reference[:minimum],1)
    while at>=0:
        result.append(-at)
        at=shifted.find(reference[:minimum],at+1)
    return tuple(sorted(result))


def offset_domain(reference,shifted,minimum):
    atlas=current_shape_atlas()
    original=range(minimum-len(shifted),len(reference)-minimum+1)
    if atlas is None:return original
    candidates=boundary_offset_cloud(reference,shifted,minimum)
    atlas.record_work('offset_filter.calls',1)
    atlas.record_work('offset_filter.original_offsets',len(original))
    atlas.record_work('offset_filter.candidate_offsets',len(candidates))
    atlas.record_work('offset_filter.pruned_offsets',len(original)-len(candidates))
    return candidates


def exact_matching_offsets(reference,shifted,minimum):
    from scripts.dynamic_local_deconvolution import agrees
    atlas=current_shape_atlas()
    for offset in offset_domain(reference,shifted,minimum):
        if agrees(reference,shifted,offset,minimum):
            if atlas is not None:atlas.record_work('offset_filter.exact_passes',1)
            yield offset


class PairedCoordinateCloud:
    """Sparse geometry points plus exact old-order logical-budget receipts.

    Bit positions name original R2 coordinate order. Removed masks contain only
    points where the old loop would call admissible_insert, not negative spans
    or points rejected by an optional coordinate boundary. No molecule ID is
    represented by these bits: original end dictionaries retain all witnesses.
    """
    def __init__(self,left,right,length,config,*,bounds=None):
        self.left,self.right=tuple(left),tuple(right)
        if len(set(self.left))!=len(self.left) or len(set(self.right))!=len(self.right):
            raise ValueError('point cloud coordinates must be distinct; owners belong to their original point')
        self.sorted_right=sorted(self.right)
        ranks={r:i for i,r in enumerate(self.right)}
        suffix=[0]*(len(self.right)+1)
        for i in range(len(self.right)-1,-1,-1):
            suffix[i]=suffix[i+1]|(1<<ranks[self.sorted_right[i]])
        bound_mask=(1<<len(self.right))-1
        if bounds is not None:
            lo,hi=bounds
            bound_mask=suffix[bisect_left(self.sorted_right,lo)]^suffix[bisect_right(self.sorted_right,hi)]
        low=max(0,config.minimum_insert-length);high=config.maximum_insert-length
        allowed=tuple(sorted({n-length for n in config.allowed_inserts
                              if n>=length and config.minimum_insert<=n<=config.maximum_insert}))
        rows=[];total=0
        for a in self.left:
            chargeable=suffix[bisect_left(self.sorted_right,a)]&bound_mask
            if bounds is not None and not bounds[0]<=a<=bounds[1]:chargeable=0
            if config.allowed_inserts:
                positions=[ranks[a+d] for d in allowed if a+d in ranks and chargeable&(1<<ranks[a+d])]
                selected=sum(1<<i for i in positions)
            elif high<low:selected=0
            else:
                selected=(suffix[bisect_left(self.sorted_right,a+low)]^
                          suffix[bisect_right(self.sorted_right,a+high)])&chargeable
            rows.append((selected,chargeable&~selected));total+=selected.bit_count()
        self.rows=tuple(rows);self.candidates=total
        self.cartesian=len(self.left)*len(self.right)

    def steps(self):
        """(left,right,credit-before), with a final (None,None,tail-credit)."""
        for a,(selected,removed) in zip(self.left,self.rows):
            charged=0;remaining=selected
            while remaining:
                bit=remaining&-remaining;i=bit.bit_length()-1
                before=(removed&(bit-1)).bit_count()
                yield a,self.right[i],before-charged
                charged=before;remaining^=bit
            tail=removed.bit_count()-charged
            if tail:yield None,None,tail

    def steps_with_extra(self,extra):
        """Sorted-layout variant for trunk union with one-end inferred points."""
        if tuple(sorted(self.left))!=self.left or tuple(self.sorted_right)!=self.right:
            raise ValueError('sorted point cloud required')
        layouts=set(extra)
        removed_rows=[removed for _,removed in self.rows]
        for a,b in layouts:
            i=bisect_left(self.left,a);j=bisect_left(self.right,b)
            if i<len(self.left) and self.left[i]==a and j<len(self.right) and self.right[j]==b:
                removed_rows[i]&=~(1<<j) # A reintroduced point pays its real call.
        for a,(selected,_) in zip(self.left,self.rows):
            while selected:
                bit=selected&-selected;i=bit.bit_length()-1
                layouts.add((a,self.right[i]));selected^=bit
        prefix=[0]
        for removed in removed_rows:prefix.append(prefix[-1]+removed.bit_count())
        charged=0
        for a,b in sorted(layouts):
            i=bisect_left(self.left,a);before=prefix[i]
            if i<len(self.left) and self.left[i]==a:
                j=bisect_left(self.right,b)
                before+=(removed_rows[i]&((1<<j)-1)).bit_count()
            yield a,b,before-charged
            charged=before
        if prefix[-1]>charged:yield None,None,prefix[-1]-charged


def paired_cloud(left,right,length,config,*,bounds=None,namespace='paired_filter'):
    atlas=current_shape_atlas()
    charge=getattr(atlas,'shape_logical_charge',None) if atlas is not None else None
    if atlas is None or not callable(charge):return None
    left,right=tuple(left),tuple(right);size=len(left)*len(right)
    atlas.record_work(namespace+'.cartesian_points',size)
    # Cost/memory fallback, never a biological threshold or prefix answer.
    integers=(*left,*right,length,config.minimum_insert,config.maximum_insert,*config.allowed_inserts)
    if (size<32 or max(len(left),len(right),0)>4096 or any(type(n) is not int for n in integers)
            or len(set(left))!=len(left) or len(set(right))!=len(right)
            or (bounds is not None and bounds[0]>bounds[1])
            or (bounds is not None and any(type(n) is not int for n in bounds))):
        atlas.record_work(namespace+'.fallback_points',size);return None
    cloud=PairedCoordinateCloud(left,right,length,config,bounds=bounds)
    if cloud.candidates>=size*.9:
        atlas.record_work(namespace+'.fallback_points',size);return None
    atlas.record_work(namespace+'.candidate_points',cloud.candidates)
    atlas.record_work(namespace+'.pruned_points',size-cloud.candidates)
    return cloud


def credited_steps(steps,namespace='paired_filter'):
    atlas=current_shape_atlas()
    for a,b,credit in steps:
        if credit:
            atlas.record_work(namespace+'.logical_geometry_charged',credit)
            atlas.shape_logical_charge(credit)
        if a is not None:yield a,b
