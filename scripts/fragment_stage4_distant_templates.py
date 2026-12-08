"""Reference-developed distant PE150 assays; sequence-only transfer nominations.

learn uses disclosed development libraries and the historical independent mapper.
select uses only frozen shared/private read words, raw pairs, and library geometry.
Neither endpoint changes inference, labels genome presence, or fabricates bridges.
"""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict, deque
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, groupby
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import Thread
from zlib import crc32

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_real_fastq import fastq_pairs, seed_offset, admissible_seed_quality


CORE = 38
PRIVATE = 55


def file_sha(path):
    with Path(path).open("rb") as handle:
        from hashlib import file_digest
        return file_digest(handle, "sha256").hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, payload):
    with Path(path).open("x") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")


def canonical(word):
    return min(word, reverse_complement(word))


def complex_word(word):
    counts = Counter(word)
    if set(counts) - set("ACGT") or len(counts) < 3:
        return False
    entropy = -sum((n / len(word)) * math.log2(n / len(word)) for n in counts.values())
    longest = max(len(tuple(run)) for _, run in groupby(word))
    return entropy >= 1.65 and longest <= 7 and len({word[i:i+8] for i in range(len(word)-7)}) >= 20


def _material(manifest):
    material = read_json(manifest)
    paths = tuple(map(Path, material["files"]))
    if len(paths) != 2:
        raise ValueError("paired FASTQ files required")
    for path in paths:
        if file_sha(path) != material["file_sha256"][str(path)]:
            raise ValueError("frozen FASTQ changed")
    return material, paths


def eligible(row, geometry):
    if (crc32(row.pair_id.encode()) % 8 == 0 or len(row.r1) != 150 or len(row.r2) != 150 or
            len(row.q1) != 150 or len(row.q2) != 150 or set(row.r1 + row.r2) - set("ACGT") or
            not admissible_seed_quality(row, geometry["overlap"], True)):
        return None
    offset = seed_offset(row, geometry["overlap"])
    return offset if offset is not None and geometry["minimum_insert"] <= 150 + offset <= geometry["maximum_insert"] else None


def core_relative_starts(row, word, offset):
    """Keep placement alternatives; a multiply placed molecule is not extra starts."""
    values = set()
    for origin, sequence in ((0, row.r1), (offset, reverse_complement(row.r2))):
        for rev, target in ((False, word), (True, reverse_complement(word))):
            at = sequence.find(target)
            while at >= 0:
                position = origin + at
                values.add((position - offset - 112, position - 112) if rev else (-position, offset-position))
                at = sequence.find(target, at+1)
    return tuple(sorted(values))


_NATIVE = r'''
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using Word=__uint128_t;
struct Hash {std::size_t operator()(Word x) const {
    std::uint64_t a=x, b=x>>64; a^=b*0x9e3779b97f4a7c15ULL;
    a^=a>>30; a*=0xbf58476d1ce4e5b9ULL; a^=a>>27; a*=0x94d049bb133111ebULL; return a^(a>>31);
}};
Word encoded(const std::string& s) {Word n=0;for(char c:s)n=(n<<2)|std::string("ACGT").find(c);return n;}
std::string decoded(Word n,int k) {std::string s(k,'A');for(int i=k-1;i>=0;--i){s[i]="ACGT"[n&3];n>>=2;}return s;}
struct Entry {Word key;int contig,position;};
struct Window {std::uint64_t hash;Word key;int position;};
bool complex(const std::string& s) {
 int counts[4]={},run=0,longest=0;char previous=0;std::unordered_set<std::string> words;
 for(char c:s){++counts[std::string("ACGT").find(c)];run=c==previous?run+1:1;longest=std::max(longest,run);previous=c;}
 double entropy=0;int bases=0;for(int n:counts)if(n){++bases;double p=double(n)/s.size();entropy-=p*std::log2(p);}
 for(std::size_t i=0;i+8<=s.size();++i)words.insert(s.substr(i,8));
 return bases>=3 && entropy>=1.65 && longest<=7 && words.size()>=20;
}
int reference(const char* path) {
 std::ifstream input(path);if(!input)return 2;
 std::vector<std::string> names;std::vector<Entry> all;all.reserve(8000000);
 std::string line;int contig=-1,position=-1,valid=0,last=-1;Word f=0,r=0,mask=(Word(1)<<76)-1;std::deque<Window> window;
 while(std::getline(input,line)) {
  if(line.empty())continue;
  if(line[0]=='>'){names.push_back(line.substr(1,line.find_first_of(" \t")-1));++contig;position=-1;valid=0;last=-1;f=r=0;window.clear();continue;}
  for(char c:line) {
   ++position;auto b=std::string("ACGT").find(c);
   if(b==std::string::npos){valid=0;f=r=0;window.clear();last=-1;continue;}
   f=((f<<2)|b)&mask;r=(r>>2)|(Word(3-b)<<74);++valid;if(valid<38)continue;
   int start=position-37;Word key=std::min(f,r);std::uint64_t h=Hash{}(key);
   while(!window.empty() && window.front().position<start-23)window.pop_front();
   while(!window.empty() && window.back().hash>h)window.pop_back();
   window.push_back({h,key,start});
   if(valid>=61 && window.front().position!=last){auto x=window.front();all.push_back({x.key,contig,x.position});last=x.position;}
  }
 }
 std::sort(all.begin(),all.end(),[](auto a,auto b){return a.key!=b.key?a.key<b.key:a.contig!=b.contig?a.contig<b.contig:a.position<b.position;});
 for(std::size_t i=0;i<all.size();) {
  std::size_t j=i+1;while(j<all.size() && all[j].key==all[i].key)++j;
  if(j-i>=2 && j-i<=64 && (all[i].contig!=all[j-1].contig || all[j-1].position-all[i].position>1100)) {
   auto word=decoded(all[i].key,38);if(complex(word))for(auto p=i;p<j;++p)std::cout<<word<<'\t'<<names[all[p].contig]<<'\t'<<all[p].position<<'\n';
  }
  i=j;
 }
 std::cerr<<"reference_minimizers "<<all.size()<<'\n';return 0;
}
int locate(const char* panel,const char* keys) {
 std::ifstream list(keys),input(panel);if(!list || !input)return 2;
 std::unordered_set<Word,Hash> wanted;std::string word,line,name;while(list>>word)wanted.insert(encoded(word));
 Word f=0,r=0,mask=(Word(1)<<76)-1;int position=-1,valid=0;
 while(std::getline(input,line)) {
  if(line.empty())continue;
  if(line[0]=='>'){name=line.substr(1,line.find_first_of(" \t")-1);position=-1;valid=0;f=r=0;continue;}
  for(char c:line){++position;auto code=std::string("ACGT").find(c);if(code==std::string::npos){valid=0;f=r=0;continue;}
   f=((f<<2)|code)&mask;r=(r>>2)|(Word(3-code)<<74);++valid;if(valid<38)continue;auto key=std::min(f,r);
   if(wanted.count(key))std::cout<<decoded(key,38)<<'\t'<<name<<'\t'<<position-37<<'\n';
  }
 }
 return 0;
}
struct Tag {int family,side;};
int reads(const char* path) {
 std::ifstream input(path);if(!input)return 2;
 std::unordered_map<Word,std::vector<int>,Hash> cores;std::unordered_map<Word,std::vector<Tag>,Hash> private_words;
 std::string line,word;int family,side;
 while(std::getline(input,line)){std::istringstream in(line);in>>family>>side>>word;if(side<0)cores[encoded(word)].push_back(family);else private_words[encoded(word)].push_back({family,side});}
 std::string name,a,b,qa,qb;Word m38=(Word(1)<<76)-1,m55=(Word(1)<<110)-1;
 while(std::getline(std::cin,line)) {
  std::istringstream in(line);if(!(in>>name>>a>>b>>qa>>qb))return 3;
  std::unordered_set<int> found;std::unordered_map<int,int> flags;
  for(int mate=0;mate<2;++mate) {
   auto& seq=mate?b:a;auto& q=mate?qb:qa;Word f38=0,r38=0,f55=0,r55=0;int valid=0,last_bad=-1;
   for(std::size_t i=0;i<seq.size();++i) {
    auto code=std::string("ACGT").find(seq[i]);if(code==std::string::npos){valid=0;f38=r38=f55=r55=0;last_bad=i;continue;}
    if(q[i]<'5')last_bad=i;
    f38=((f38<<2)|code)&m38;r38=(r38>>2)|(Word(3-code)<<74);
    f55=((f55<<2)|code)&m55;r55=(r55>>2)|(Word(3-code)<<108);++valid;
    if(valid>=38 && int(i)-last_bad>=38){auto it=cores.find(std::min(f38,r38));if(it!=cores.end())for(int f:it->second)found.insert(f);}
    if(valid>=55 && int(i)-last_bad>=55){auto it=private_words.find(std::min(f55,r55));if(it!=private_words.end())for(auto t:it->second)flags[t.family]|=1<<t.side;}
   }
  }
  std::vector<int> ordered(found.begin(),found.end());std::sort(ordered.begin(),ordered.end());
  for(int f:ordered)std::cout<<f<<'\t'<<flags[f]<<'\t'<<name<<'\t'<<a<<'\t'<<b<<'\t'<<qa<<'\t'<<qb<<'\n';
 }
 return 0;
}
int main(int argc,char**argv){std::ios::sync_with_stdio(false);std::cin.tie(nullptr);if(argc==4 && std::string(argv[1])=="locate")return locate(argv[2],argv[3]);if(argc!=3)return 2;return std::string(argv[1])=="reference"?reference(argv[2]):reads(argv[2]);}
'''


@lru_cache(maxsize=1)
def _native():
    compiler = shutil.which("c++") or shutil.which("clang++") or shutil.which("g++")
    if not compiler:
        raise RuntimeError("existing C++17 compiler required for exact streaming word indexes")
    temporary = TemporaryDirectory(prefix="helixatlas-distant-")
    source, binary = Path(temporary.name)/"index.cpp", Path(temporary.name)/"index"
    source.write_text(_NATIVE)
    subprocess.run([compiler, "-O3", "-std=c++17", str(source), "-o", str(binary)], check=True, capture_output=True)
    return binary, temporary


def _references(path):
    sequences, header, parts = {}, None, []
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    sequences[header] = "".join(parts).upper()
                header, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if header is not None:
        sequences[header] = "".join(parts).upper()
    return sequences


def _reference_groups(panel, cache, maximum):
    binary, _ = _native()
    with Path(cache).open("x") as target:
        subprocess.run([str(binary), "reference", str(panel)], stdout=target, check=True)
    queues = defaultdict(list)
    with Path(cache).open() as src:
        for word, group in groupby((line.split() for line in src), key=lambda row: row[0]):
            loci = [(r[1], int(r[2])) for r in group]
            members = sorted({contig.split("|")[0] for contig, _ in loci})
            label = tuple(members)
            queues[label].append((word, loci))
    # Fixed, reference-only balancing; no future data or completion labels.
    result, used = [], set()
    pending = {k: deque(v) for k, v in sorted(queues.items())}
    while pending and len(result) < maximum:
        for label in list(pending):
            queue = pending[label]
            chosen = None
            while queue:
                word, loci = queue.popleft()
                signature = tuple((c, p//1000) for c, p in loci)
                if signature not in used:
                    used.add(signature)
                    chosen = word, loci
                    break
            if chosen:
                result.append(chosen)
            if not queue:
                del pending[label]
            if len(result) == maximum:
                break
    return result


def _private_loci(groups, references):
    prepared = {}
    for word, locations in groups:
        # Merge nearby repeated occurrences; they are one local family side.
        loci = []
        for contig, positions in groupby(sorted(locations), key=lambda row: row[0]):
            cluster = []
            for _, position in positions:
                if cluster and position-cluster[-1] > 1100:
                    loci.append((contig, tuple(cluster)))
                    cluster = []
                cluster.append(position)
            if cluster:
                loci.append((contig, tuple(cluster)))
        if len(loci) < 2:
            continue
        contexts = [references[c][max(0, min(ps)-310):max(ps)+CORE+310] for c, ps in loci]
        sides = []
        for index, (contig, positions) in enumerate(loci):
            seq = references[contig]
            candidates = set()
            for position in positions:
                low, high = max(0, position-150), min(len(seq)-PRIVATE, position+CORE+150-PRIVATE)
                for start in {*range(low, high+1, 11), max(0, position-PRIVATE), min(len(seq)-PRIVATE, position+CORE)}:
                    tag = canonical(seq[start:start+PRIVATE])
                    if len(tag) != PRIVATE or not complex_word(tag):
                        continue
                    other = reverse_complement(tag)
                    if not any(tag in context or other in context for j, context in enumerate(contexts) if j != index):
                        candidates.add(tag)
            sides.append(dict(contig=contig, positions=positions, private_words=sorted(candidates)))
        if sum(bool(side["private_words"]) for side in sides) >= 2:
            prepared[word] = sides
    return prepared


def repeat_families(templates, span=302):
    """Conservative source families: cores within one PE fragment may be correlated.

    Sharing a member label is insufficient; an actual reference occurrence on
    the same contig must connect the words within the declared fragment span.
    """
    parent = {t["shared_word"]: t["shared_word"] for t in templates}
    def find(word):
        while parent[word] != word:
            parent[word] = parent[parent[word]]
            word = parent[word]
        return word
    points = defaultdict(set)
    for template in templates:
        for side in template["sides"]:
            for at in side["locus"]["positions"]:
                points[side["locus"]["contig"]].add((at, template["shared_word"]))
    for entries in points.values():
        ordered = sorted(entries)
        for (a, x), (b, y) in zip(ordered, ordered[1:]):
            if b-a <= span:
                left, right = find(x), find(y)
                parent[max(left, right)] = min(left, right)
    groups = defaultdict(list)
    for word in parent:
        groups[find(word)].append(word)
    labels = {word: "repeat38-"+sha256("|".join(sorted(words)).encode()).hexdigest()[:16]
              for words in groups.values() for word in words}
    return [dict(template, repeat_family=labels[template["shared_word"]]) for template in templates]


def _sam_observation(name, first, second):
    def original(row):
        return (reverse_complement(row[9]), row[10][::-1]) if int(row[1]) & 16 else (row[9], row[10])
    r1, q1 = original(first)
    r2, q2 = original(second)
    return PairObservation(name, r1, r2, q1, q2)


def _observed_tag(tag, sam_rows):
    for row in sam_rows:
        for word in (tag, reverse_complement(tag)):
            at = row[9].find(word)
            while at >= 0:
                if min(row[10][at:at+len(word)]) >= "5":
                    return True
                at = row[9].find(word, at+1)
    return False


def learn(stage, panel, manifests, output, *, maximum_reference_groups=1024, maximum_families=64):
    """Build only from disclosed old libraries; every kept side is read-witnessed."""
    output, stage, panel = Path(output), Path(stage), Path(panel)
    output.parent.mkdir(parents=True, exist_ok=True)
    if maximum_reference_groups < 1 or maximum_families < 1:
        raise ValueError("positive development catalog bounds required")
    reference_index = output.parent/(output.stem+"-reference-minimizers.tsv")
    proposed = _reference_groups(panel, reference_index, maximum_reference_groups)
    # Sparse minimizers nominate words only. Recover EVERY reference occurrence
    # of those words before deciding which local flanks are private.
    core_file = output.parent/(output.stem+"-core-words.txt")
    with core_file.open("x") as handle:
        handle.write("".join(word+"\n" for word, _ in proposed))
    full_index = output.parent/(output.stem+"-full-loci.tsv")
    binary, _ = _native()
    with full_index.open("x") as handle:
        subprocess.run([str(binary), "locate", str(panel), str(core_file)], stdout=handle, check=True)
    occurrences = defaultdict(list)
    with full_index.open() as handle:
        for line in handle:
            word, contig, position = line.split()
            occurrences[word].append((contig, int(position)))
    groups = [(word, sorted(occurrences[word])) for word, _ in proposed if 2 <= len(occurrences[word]) <= 64]
    templates = _private_loci(groups, _references(panel))
    by_contig = defaultdict(list)
    for word, sides in templates.items():
        for side, locus in enumerate(sides):
            for position in locus["positions"]:
                by_contig[locus["contig"]].append((position, word, side))
    by_contig = {c: sorted(v) for c, v in by_contig.items()}
    offsets = {c: [x[0] for x in values] for c, values in by_contig.items()}
    sys.path.insert(0, str(stage/"metadata"))
    from mock_reference_calibration import mapped_pairs
    support = defaultdict(lambda: defaultdict(lambda: dict(ids=set(), starts=set())))
    observations, provenance, mapped_members = {}, [], Counter()
    for manifest in map(Path, manifests):
        material, paths = _material(manifest)
        provenance.append(dict(manifest=str(manifest.resolve()), sha256=file_sha(manifest), run=material.get("run")))
        mapped, eligible_hits = 0, 0
        for name, first, second, length in mapped_pairs(panel, paths, 4):
            mapped += 1
            mapped_members[first[2].split("|")[0]] += 1
            records, starts = by_contig.get(first[2], ()), offsets.get(first[2], ())
            if not records:
                continue
            hits = set()
            for row in (first, second):
                origin = int(row[3])-1
                for position, word, side in records[bisect_left(starts, origin):bisect_right(starts, origin+150-CORE)]:
                    at = position-origin
                    observed = row[9][at:at+CORE]
                    if canonical(observed) == word and min(row[10][at:at+CORE]) >= "5":
                        hits.add((word, side))
            if not hits:
                continue
            observation = _sam_observation(name, first, second)
            seed_insert = eligible(observation, material["geometry"])
            if seed_insert is None:
                continue
            signature = (first[2], int(first[3]), int(second[3]), bool(int(first[1]) & 16), bool(int(second[1]) & 16))
            used = False
            for word, side in sorted(hits):
                locus = templates[word][side]
                private = [tag for tag in locus["private_words"] if _observed_tag(tag, (first, second))]
                for tag in private:
                    entry = support[word, side][tag]
                    entry["ids"].add(name)
                    entry["starts"].add(signature)
                used |= bool(private)
            if used:
                eligible_hits += 1
                previous = observations.setdefault(name, dict(id=name, r1=observation.r1, r2=observation.r2,
                    q1=observation.q1, q2=observation.q2, reference_paired_starts=signature,
                    seed_insert=150+seed_insert, reference_insert=length))
                if previous["r1"] != observation.r1 or previous["r2"] != observation.r2:
                    raise ValueError("physical ID reused with different observations")
        provenance[-1].update(reference_mapped_pairs=mapped, eligible_private_core_fragments=eligible_hits)
    candidates = []
    for word, loci in sorted(templates.items()):
        supported = []
        for side, locus in enumerate(loci):
            tags = {tag: entry for tag, entry in support[word, side].items() if len(entry["starts"]) >= 2}
            ids = sorted(set().union(*(entry["ids"] for entry in tags.values()))) if tags else []
            starts = {tuple(observations[n]["reference_paired_starts"]) for n in ids}
            if len(starts) >= 2:
                supported.append(dict(locus=locus, private_words=sorted(tags), ids=ids,
                    independent_paired_starts=sorted(starts), independent_start_count=len(starts), physical_count=len(ids),
                    word_support={tag:dict(physical_count=len(v["ids"]), independent_start_count=len(v["starts"])) for tag, v in tags.items()}))
        for left, right in combinations(supported, 2):
            a, b = left["locus"], right["locus"]
            if a["contig"] == b["contig"] and abs(a["positions"][0]-b["positions"][0]) <= 1100:
                continue
            pair = sorted((left, right), key=lambda side: (side["locus"]["contig"], side["locus"]["positions"]))
            family = sha256(json.dumps([word,[(s["locus"]["contig"],s["locus"]["positions"]) for s in pair]],sort_keys=True).encode()).hexdigest()[:16]
            candidates.append(dict(id="distant38-"+family, shared_word=word, sides=pair,
                weakest_independent_starts=min(s["independent_start_count"] for s in pair),
                member_pair=tuple(s["locus"]["contig"].split("|")[0] for s in pair)))
    candidates = repeat_families(candidates)
    ranked = sorted(candidates, key=lambda f: (-f["weakest_independent_starts"], f["member_pair"], f["shared_word"], f["id"]))
    buckets, seen_regions = defaultdict(deque), []
    for family in ranked:
        loci = [s["locus"] for s in family["sides"]]
        if any(all(a["contig"] == b["contig"] and abs(a["positions"][0]-b["positions"][0]) <= 302
                   for a,b in zip(loci, previous)) for previous in seen_regions):
            continue
        seen_regions.append(loci)
        buckets[family["repeat_family"]].append(family)
    selected = []
    while buckets and len(selected) < maximum_families:
        for key in sorted(list(buckets)):
            selected.append(buckets[key].popleft())
            if not buckets[key]:
                del buckets[key]
            if len(selected) == maximum_families:
                break
    used_ids = {n for family in selected for side in family["sides"] for n in side["ids"]}
    catalog = dict(schema="helixatlas.distant-38-templates.v1", development_only=True, reference_used_for_learning=True,
        core_width=CORE, private_width=PRIVATE, minimum_independent_starts=2,
        reference_sha256=file_sha(panel), development=provenance,
        reference_groups_examined=len(groups), groups_with_private_reference_contexts=len(templates),
        read_supported_distant_pairs=len(candidates), repeat_families=len({f["repeat_family"] for f in selected}),
        repeat_family_definition="shared cores connected within 302 reference bp on an actual same contig", families=selected,
        observations={n: observations[n] for n in sorted(used_ids)},
        mapped_member_fragments=dict(mapped_members),
        bounds=dict(maximum_reference_groups=maximum_reference_groups, maximum_families=maximum_families,
                    reference_minimizer_window=24, maximum_reference_occurrences=64),
        reference_index_sha256=file_sha(reference_index), reference_occurrences_sha256=file_sha(full_index))
    write_json(output, catalog)
    return catalog


def _read_matches(paths, families):
    binary, _ = _native()
    with TemporaryDirectory(prefix="helixatlas-distant-transfer-") as temporary:
        keys = Path(temporary)/"words.tsv"
        with keys.open("w") as handle:
            for index, family in enumerate(families):
                print(index, -1, family["shared_word"], file=handle)
                for side, entry in enumerate(family["sides"]):
                    for word in entry["private_words"]:
                        print(index, side, word, file=handle)
        errors = []
        process = subprocess.Popen([str(binary), "reads", str(keys)], stdin=subprocess.PIPE,
                                   stdout=subprocess.PIPE, text=True)
        def produce():
            try:
                for row in fastq_pairs(*paths):
                    if (crc32(row.pair_id.encode()) % 8 and len(row.r1) == len(row.r2) == len(row.q1) == len(row.q2) == 150 and
                            not set(row.r1 + row.r2)-set("ACGT")):
                        print(row.pair_id, row.r1, row.r2, row.q1, row.q2, sep="\t", file=process.stdin)
            except BaseException as error:
                errors.append(error)
            finally:
                process.stdin.close()
        writer = Thread(target=produce, daemon=True)
        writer.start()
        try:
            for line in process.stdout:
                family, flags, name, a, b, qa, qb = line.rstrip("\n").split("\t")
                yield int(family), int(flags), PairObservation(name, a, b, qa, qb)
        finally:
            process.stdout.close()
            writer.join()
            code = process.wait()
        if errors:
            raise errors[0]
        if code:
            raise subprocess.CalledProcessError(code, process.args)


def select(manifest, catalog_file, output=None, *, max_families=8):
    """Sequence-only nominations; reference loci never participate in selection."""
    if type(max_families) is not int or not 1 <= max_families <= 8:
        raise ValueError("one through eight frozen template families per slice")
    material, paths = _material(Path(manifest))
    catalog = read_json(catalog_file)
    if catalog.get("schema") != "helixatlas.distant-38-templates.v1":
        raise ValueError("unsupported frozen template schema")
    families = catalog["families"]
    if catalog.get("core_width") != CORE or catalog.get("private_width") != PRIVATE:
        raise ValueError("frozen word widths differ from the exact matcher")
    if len({f["id"] for f in families}) != len(families):
        raise ValueError("template IDs must be unique")
    for family in families:
        core = family["shared_word"]
        if len(core) != CORE or not complex_word(core) or canonical(core) != core or len(family["sides"]) != 2:
            raise ValueError("invalid frozen core or family sides")
        for side in family["sides"]:
            if not side["private_words"] or any(len(w) != PRIVATE or not complex_word(w) or canonical(w) != w for w in side["private_words"]):
                raise ValueError("invalid frozen private read words")
        if set(family["sides"][0]["private_words"]) & set(family["sides"][1]["private_words"]):
            raise ValueError("private side words overlap")
    pools = [[{} for _ in range(2)] for _ in families]
    signatures = [[set() for _ in range(2)] for _ in families]
    counts = [Counter() for _ in families]
    seen = {}
    seen_families = [set() for _ in families]
    for index, flags, row in _read_matches(paths, families):
        old = seen.setdefault(row.pair_id, (row.r1, row.r2, row.q1, row.q2))
        if old != (row.r1, row.r2, row.q1, row.q2):
            raise ValueError("physical ID has inconsistent read content")
        if row.pair_id in seen_families[index]:
            continue
        seen_families[index].add(row.pair_id)
        counts[index]["core_matched_physical_fragments"] += 1
        if flags not in (1, 2):
            counts[index]["ambiguous_private" if flags == 3 else "core_only"] += 1
            continue
        offset = eligible(row, material["geometry"])
        if offset is None:
            counts[index]["ineligible_seed"] += 1
            continue
        side = 0 if flags == 1 else 1
        placements = core_relative_starts(row, families[index]["shared_word"], offset)
        counts[index][f"eligible_side_{side}"] += 1
        if len(placements) == 1:
            signatures[index][side].add(placements[0])
        else:
            counts[index][f"ambiguous_core_placement_side_{side}"] += 1
            # Keep the ambiguity in the denominator; choose seeds only from
            # genuinely distinct paired-start observations, not their aliases.
            continue
        signature = row.r1, row.r2
        previous = pools[index][side].get(signature)
        if previous is None or row.pair_id < previous:
            pools[index][side][signature] = row.pair_id
    selected, used, audits, used_families = [], set(), [], set()
    for index, family in enumerate(families):
        choices = [sorted(pool.values()) for pool in pools[index]]
        complete = all(len(s) >= 2 for s in signatures[index]) and all(choices)
        family_label = family.get("repeat_family", family["id"])
        audits.append(dict(template=family["id"], family=family_label, **dict(counts[index]),
            distinct_sequences=[len(p) for p in pools[index]], independent_start_counts=list(map(len,signatures[index])),
            core_relative_paired_starts=[sorted(s) for s in signatures[index]], both_sides_qualified=complete))
        if not complete or len(selected) == max_families or family_label in used_families:
            continue
        pair = next(((a,b) for a in choices[0] for b in choices[1] if a != b and a not in used and b not in used), None)
        if pair:
            used.update(pair)
            used_families.add(family_label)
            selected.append(dict(seeds=list(pair), template=family["id"], family=family_label,
                strata=["reference_developed_distant_38"], shared_word=family["shared_word"]))
    result = dict(schema="helixatlas.distant-38-selection.v1", freeze_sha=file_sha(manifest),
        template_sha=file_sha(catalog_file), reference_used=False, max_families=max_families,
        templates_considered=len(families), families_considered=len({a["family"] for a in audits}),
        templates_with_both_sides=sum(a["both_sides_qualified"] for a in audits),
        families_with_both_sides=len({a["family"] for a in audits if a["both_sides_qualified"]}),
        family_counts=audits, selected=selected)
    if output is not None:
        write_json(output, result)
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    training = commands.add_parser("learn")
    training.add_argument("--stage", type=Path, required=True)
    training.add_argument("--panel", type=Path, required=True)
    training.add_argument("--manifests", type=Path, nargs="+", required=True)
    training.add_argument("--output", type=Path, required=True)
    training.add_argument("--maximum-reference-groups", type=int, default=1024)
    training.add_argument("--maximum-families", type=int, default=64)
    transfer = commands.add_parser("select")
    transfer.add_argument("manifest", type=Path)
    transfer.add_argument("catalog_file", type=Path)
    transfer.add_argument("output", type=Path)
    transfer.add_argument("--max-families", type=int, default=8)
    args = vars(parser.parse_args())
    action = args.pop("action")
    (learn if action == "learn" else select)(**args)
