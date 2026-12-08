"""Result-equivalent acceleration of the frozen Stage 4 short-marker assay.

The assay definition lives in fragment_stage4_enrichment. This optional runner
changes representation/work only: exact accepted marker hits are encoded and
ranked by a compiled merge, without changing nominations or their hashes.
"""
from argparse import ArgumentParser
from functools import lru_cache
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from zlib import crc32

from scripts.fragment_stage4_enrichment import load_markers
from scripts.fragment_real_fastq import fastq_pairs, seed_offset, admissible_seed_quality
from scripts.fragment_stage3_acceptance import sha, read_json, write_json


_CPP = r'''
#include <algorithm>
#include <iostream>
#include <map>
#include <vector>
struct Owner { int id, allele, signature; };
struct Marker { long long key; std::vector<Owner> owners; std::vector<int> counts, alleles; };
int main() {
    std::ios::sync_with_stdio(false); std::cin.tie(nullptr);
    int count, pairs; if (!(std::cin >> count >> pairs)) return 2;
    std::vector<Marker> markers(count);
    for (auto &m : markers) {
        int owners, groups; std::cin >> m.key >> owners >> groups;
        m.counts.assign(groups,0); m.alleles.assign(groups,0);
        for (int i=0; i<owners; ++i) {
            Owner o; std::cin >> o.id >> o.allele >> o.signature;
            m.owners.push_back(o); ++m.counts[o.signature]; m.alleles[o.signature]=o.allele;
        }
    }
    for (int p=0; p<pairs; ++p) {
        int l,r; std::cin >> l >> r;
        auto &a=markers[l]; auto &b=markers[r];
        auto ac=a.counts, bc=b.counts;
        std::map<int,int> link_a,link_b;
        bool bijection=true; int common=0;
        std::size_t i=0,j=0;
        while (i<a.owners.size() && j<b.owners.size()) {
            auto x=a.owners[i]; auto y=b.owners[j];
            if (x.id<y.id) { ++i; continue; }
            if (x.id>y.id) { ++j; continue; }
            --ac[x.signature]; --bc[y.signature]; ++common;
            auto ia=link_a.find(x.allele), ib=link_b.find(y.allele);
            if ((ia!=link_a.end() && ia->second!=y.allele) ||
                (ib!=link_b.end() && ib->second!=x.allele)) bijection=false;
            link_a[x.allele]=y.allele; link_b[y.allele]=x.allele;
            ++i; ++j;
        }
        if (!bijection) continue;
        std::map<int,int> ma,mb;
        for (std::size_t g=0; g<ac.size(); ++g) if (ac[g]>0) ++ma[a.alleles[g]];
        for (std::size_t g=0; g<bc.size(); ++g) if (bc[g]>0) ++mb[b.alleles[g]];
        if (ma.size()!=2 || mb.size()!=2) continue;
        int weakest=2147483647;
        for (auto v:ma) weakest=std::min(weakest,v.second);
        for (auto v:mb) weakest=std::min(weakest,v.second);
        if (weakest<2) continue;
        bool observed=true;
        for (auto v:link_a) if (!ma.count(v.first) || !mb.count(v.second)) observed=false;
        if (!observed) continue;
        std::cout << weakest << ' ' << common << ' ' << a.key << ' ' << b.key << '\n';
    }
    return std::cin ? 0 : 3;
}
'''


@lru_cache(maxsize=1)
def _ranker():
    compiler = shutil.which("c++") or shutil.which("g++") or shutil.which("clang++")
    if not compiler:
        raise RuntimeError("optional fast marker runner requires an existing C++17 compiler")
    temporary = TemporaryDirectory(prefix="helixatlas-fast-markers-")
    folder = Path(temporary.name)
    source, binary = folder / "rank.cpp", folder / "rank"
    source.write_text(_CPP)
    subprocess.run([compiler, "-std=c++17", "-O3", str(source), "-o", str(binary)], check=True,
                   capture_output=True, text=True)
    # The cache owns the temporary directory for the lifetime of this process.
    return binary, temporary


def rank_markers(markers, pairs):
    """Return the exact frozen (-weakest,-physical_common,left,right) ranking.

    Group counts count distinct (allele, offset-signature), not read counts or
    individual offsets. Common physical owners remove a signature only when no
    exclusive owner retains it. Multiple markers per raw molecule stay linked.
    """
    if not pairs:
        return []
    binary, _ = _ranker()
    keys = sorted(markers)
    indices = {key: i for i, key in enumerate(keys)}
    names = {name for group in markers.values() for name in group}
    ids = {name: i for i, name in enumerate(sorted(names))}
    with TemporaryDirectory(prefix="helixatlas-marker-input-") as temporary:
        data = Path(temporary) / "markers.tsv"
        with data.open("w") as out:
            print(len(keys), len(pairs), file=out)
            for key in keys:
                group = markers[key]
                signatures = {value: i for i, value in enumerate(sorted(set(group.values())))}
                print(key, len(group), len(signatures), file=out)
                for name in sorted(group):
                    allele, signature = group[name]
                    print(ids[name], allele, signatures[(allele, signature)], file=out)
            for left, right in sorted(pairs):
                print(indices[left], indices[right], file=out)
        with data.open() as source:
            result = subprocess.run([str(binary)], stdin=source, check=True, capture_output=True, text=True)
    return sorted((-weakest, -common, left, right) for weakest, common, left, right in
                  (map(int, line.split()) for line in result.stdout.splitlines()))


def choose_markers(markers, ranked, eligible):
    """Frozen greedy selection, keeping all physical neighborhoods disjoint."""
    chosen, used, used_ids = [], set(), set()
    for weak, count, left, right in sorted(ranked):
        if {left, right} & used:
            continue
        x, y = markers[left], markers[right]
        common = x.keys() & y.keys()
        if used_ids.intersection(x.keys() | y.keys()):
            continue
        a, b = sorted((x.keys() - common) & eligible), sorted((y.keys() - common) & eligible)
        if not a or not b:
            continue
        chosen.append(dict(seeds=[a[0], b[0]], markers=[left, right], weakest_offsets=-weak,
                           raw_candidates_spanning=-count))
        used.update((left, right))
        used_ids.update(x.keys() | y.keys())
        if len(chosen) == 4:
            break
    return chosen


def select(folder, scanner):
    """Drop-in select(folder,scanner), emitting the identical phase-screen JSON."""
    folder = Path(folder)
    manifest = folder / "freeze.json"
    frozen = read_json(manifest)
    paths = tuple(map(Path, frozen["files"]))
    raw, hits = folder / "eligible-marker-input.tsv", folder / "marker-hits.tsv"
    with raw.open("x") as out:
        for row in fastq_pairs(*paths):
            if (crc32(row.pair_id.encode()) % 8 and len(row.r1) == len(row.r2) == 150 and
                    not set(row.r1 + row.r2) - set("ACGT")):
                print(row.pair_id, row.r1, row.r2, row.q1, row.q2, sep="\t", file=out)
    with hits.open("x") as out:
        subprocess.run([str(scanner), str(raw)], stdout=out, check=True)
    markers, pairs = load_markers(hits)
    ranked = rank_markers(markers, pairs)
    # A safe eligibility superset avoids rescanning the same owners once per
    # eligible marker pair. Extra shared owners can never become selected seeds:
    # choose_markers still requires the original pair-exclusive neighborhoods.
    candidate_markers = {key for _, _, left, right in ranked for key in (left, right)}
    candidates = {name for key in candidate_markers for name in markers[key]}
    eligible = set()
    config = frozen["geometry"]
    for row in fastq_pairs(*paths):
        if row.pair_id in candidates and admissible_seed_quality(row, config["overlap"], True):
            offset = seed_offset(row, config["overlap"])
            if offset is not None and config["minimum_insert"] <= 150 + offset <= config["maximum_insert"]:
                eligible.add(row.pair_id)
    write_json(folder / "phase-screen.json", dict(freeze_sha=sha(manifest), raw_sha=sha(raw), hits_sha=sha(hits),
        marker_count=len(markers), linked_pairs=len(pairs), eligible_marker_pairs=len(ranked),
        selected=choose_markers(markers, ranked, eligible)))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("scanner", type=Path)
    arguments = parser.parse_args()
    select(arguments.folder, arguments.scanner)
