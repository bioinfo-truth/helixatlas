"""Require the same observed pair of fragment layouts to flank an allele contrast on both sides."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations

K = 38


def read_word_range(first, second, shift):
    """Extreme starts of matching 38-mers within two actual sequenced reads."""
    lo = max(0, shift)
    hi = min(len(first), shift + len(second))
    earliest = latest = None
    run = 0
    for i in range(lo, hi):
        if first[i] != second[i-shift]:
            run = 0
            continue
        run += 1
        if run >= K:
            latest = i+1-K
            if earliest is None:
                earliest = latest
    return earliest, latest


def members_for_site(site, data, layouts):
    grouped = {}
    for allele in site['conditional_alleles']:
        for m in site['alleles'][allele]['members']:
            if not m['high_quality_count'] or None in m['starts']:
                continue
            group = m['group_id']
            key = allele, group, tuple(m['starts']), m['flipped']
            if key not in grouped:
                pids = data['skeleton']['path_ids'] if group is None else layouts[group]['path_ids']
                grouped[key] = dict(id=len(grouped), base=allele, group_id=group, starts=m['starts'],
                                    flipped=m['flipped'], path_ids=pids, quality_class_ids=[])
            grouped[key]['quality_class_ids'].append(m['quality_class_id'])
    return list(grouped.values())


def annotate_flanks(data, *, max_pair_checks=300000):
    """Keep the original alternatives. Add conditional two-sided certificates and raw addresses."""
    if max_pair_checks < 1:
        raise ValueError('A positive witness-pair bound is required')
    paths = [p['sequence'] for p in data.get('paths', ())]
    layouts = {g['group_id']: g['registered_layouts'][0] for g in data.get('groups', ()) if g['registered_layouts']}
    work = dict(witness_pairs_checked=0, read_pair_ranges_computed=0, bracketed_pairs=0,
                biallelic_sites=0, sites_with_two_sided_support=0, incomplete_sites=0)

    @lru_cache(maxsize=32768)
    def read_range(pid, other, delta):
        work['read_pair_ranges_computed'] += 1
        return read_word_range(paths[pid],paths[other],delta)

    def anchors(a, b, site):
        left = right = None
        for i, (pid, start) in enumerate(zip(a['path_ids'],a['starts'],strict=True)):
            for j, (other, origin) in enumerate(zip(b['path_ids'],b['starts'],strict=True)):
                lo, hi = read_range(pid,other,origin-start)
                if lo is None:
                    continue
                first, last = start+lo, start+hi
                if first+K <= site and (left is None or first < left[0]):
                    left = (first,i,j)
                if last > site and (right is None or last > right[0]):
                    right = (last,i,j)
        if left is None or right is None:
            return None
        return [dict(start=p,end=p+K,mates=[i,j]) for p,i,j in (left,right)]

    for site in data.get('allele_support', ()):
        if len(site['conditional_alleles']) < 2:
            continue
        work['biallelic_sites'] += 1
        members = members_for_site(site,data,layouts)
        by_base = defaultdict(list)
        for m in members:
            by_base[m['base']].append(m)
        pairs = []
        supported = []
        checks = sum(len(by_base[x])*len(by_base[y]) for x,y in combinations(by_base,2))
        if checks > max_pair_checks - work['witness_pairs_checked']:
            work['incomplete_sites'] += 1
            site['flank_evidence'] = dict(status='resource_unresolved', members=members,
                                          pairs=[],supported_allele_pairs=[],potential_pairs=checks)
            continue
        for x,y in combinations(sorted(by_base),2):
            start_sets = [set(),set()]
            for a in by_base[x]:
                for b in by_base[y]:
                    work['witness_pairs_checked'] += 1
                    sa = (*a['starts'],a['flipped'])
                    sb = (*b['starts'],b['flipped'])
                    if sa == sb or a['group_id'] == b['group_id']:
                        continue
                    witnesses = anchors(a,b,site['site'])
                    if witnesses is None:
                        continue
                    pairs.append(dict(members=[a['id'],b['id']],anchors=witnesses))
                    start_sets[0].add(sa)
                    start_sets[1].add(sb)
            if all(len(starts) >= 2 for starts in start_sets):
                supported.append([x,y])
        work['bracketed_pairs'] += len(pairs)
        work['sites_with_two_sided_support'] += bool(supported)
        site['flank_evidence'] = dict(status='two_sided_supported' if supported else 'unresolved',
                                      members=members,pairs=pairs,supported_allele_pairs=supported,
                                      origin_unresolved=True)
    data['flank_work'] = work
    return data
