"""Indexed physical PE150 observations for a complete paired FASTQ library."""
from argparse import ArgumentParser
import ctypes as ct
import json
import mmap
import os
from pathlib import Path
import sqlite3
import subprocess
from tempfile import gettempdir, mkdtemp
import threading
from time import monotonic

from helixatlas_path.solver import PairObservation
from scripts.fragment_whole_qc import adapter_settings, cutadapt_version, digest, locked, prepare_qc, timed_run

LEGACY = "helixatlas-whole-PE150-v1"
SCHEMA = "helixatlas-whole-PE150-v2"
SOURCE = Path(__file__).with_suffix(".cpp")
FILES = ("physical.sqlite", "names.bin", "name-offsets.u64", "quality.bin", "raw-tails.bin",
         "sequences.bin", "row-group.u32", "member-offsets.u32", "members.u32",
         "keys.u32", "posting-offsets.u64", "postings.u32")
CATEGORIES = ("analysis_ready", "unsupported_length", "short_pairs", "calibration_hash", "uncallable_after_hash_filter")


def native(shared=False):
    cache = Path(gettempdir())/f"helixatlas-whole-index-{os.getuid()}"
    cache.mkdir(exist_ok=True)
    binary = cache/(digest(SOURCE) + (".so" if shared else ".run"))
    with locked(cache/"compile.lock"):
        if not binary.exists():
            temp = binary.with_suffix(".tmp")
            flags = ["-shared", "-fPIC", "-DHX_LIBRARY"] if shared else []
            subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", *flags, str(SOURCE),
                            "-lsqlite3", "-lz", "-o", str(temp)], check=True)
            os.replace(temp, binary)
    return binary


def validate_index(index_dir, *, r1=None, r2=None, cutadapt=None):
    root = Path(index_dir)
    m = json.loads((root/"manifest.json").read_bytes())
    if m["schema"] != SCHEMA or set(m["files"]) != set(FILES):
        raise ValueError("Unexpected whole-library index schema or file inventory")
    expected_implementation = dict(native_sha256=digest(SOURCE),
                                   qc_sha256=digest(Path(__file__).with_name("fragment_whole_qc.py")))
    if m.get("implementation") != expected_implementation:
        raise ValueError("Whole-library index implementation changed; use a fresh index directory")
    version = cutadapt_version(cutadapt) if cutadapt is not None else m["settings"]["cutadapt_version"]
    if m["settings"] != dict(inputs=m["inputs"], **adapter_settings(version)):
        raise ValueError("Different adapter program version or PE150 QC settings")
    if m.get("observation_filter") != "PE150, then CRC32(physical ID) mod 8 != 0, then uppercase ACGT":
        raise ValueError("Incompatible observation filtering semantics")
    counts = m["counts"]
    if (sum(counts[c] for c in CATEGORIES) != counts["input_pairs"]
            or counts["pe150_pairs"] != counts["analysis_ready"] + counts["calibration_hash"] + counts["uncallable_after_hash_filter"]):
        raise ValueError("Inconsistent global observation denominators")
    for name, entry in m["files"].items():
        p = root/name
        if p.stat().st_size != entry["bytes"] or digest(p) != entry["sha256"]:
            raise ValueError(f"Changed whole-library index file: {name}")
    if (r1 is None) != (r2 is None):
        raise ValueError("Verification requires both raw mates")
    if r1 is not None:
        for p, record in zip((r1, r2), m["inputs"], strict=True):
            if digest(p) != record["sha256"]:
                raise ValueError(f"Different raw FASTQ input: {p}")
    return m


def build_index(r1, r2, index_dir, *, cutadapt):
    root = Path(index_dir).resolve()
    root.parent.mkdir(parents=True, exist_ok=True)
    with locked(root.parent/(root.name+".lock")):
        if root.exists():
            return validate_index(root, r1=r1, r2=r2, cutadapt=cutadapt)
        qc_dir = root.parent/(root.name+".qc")
        qc = prepare_qc(r1,r2,qc_dir,cutadapt=cutadapt)
        work = Path(mkdtemp(prefix=f".{root.name}-",dir=root.parent))
        sources = [p["path"] for p in qc["settings"]["inputs"]]
        metrics = timed_run([native(), work, *sources, *(qc_dir/f"trimmed-{i}.fastq" for i in (1,2))],work/"ingest.json")
        counts = json.loads((work/"ingest.json").read_bytes())
        stages = dict(qc["stages"], index=metrics)
        for key in ("classify_ingest_seconds", "posting_sort_seconds"):
            stages["index"][key] = counts.pop(key)
        if counts["input_pairs"] != qc["input_pairs"] or sum(counts[c] for c in CATEGORIES) != counts["input_pairs"]:
            raise ValueError("Input and disposition denominators disagree")
        start=monotonic()
        records = {name:dict(bytes=(work/name).stat().st_size, sha256=digest(work/name)) for name in FILES}
        for p, stored in zip(sources,qc["settings"]["inputs"],strict=True):
            if digest(p)!=stored["sha256"]:raise ValueError(f"Raw file changed during processing: {p}")
        stages["seal"] = dict(wall_seconds=monotonic()-start)
        m = dict(schema=SCHEMA, inputs=qc["settings"]["inputs"], settings=qc["settings"],
                 observation_filter="PE150, then CRC32(physical ID) mod 8 != 0, then uppercase ACGT",
                 original_mates="Raw lengths 150 or 151, prefix 150 before trimming. Original tail and quality retained for every admitted ID.",
                 adapter_exact_fallback=25, retrieval=dict(window=25, canonical_minimizer=15, group_key="ordered R1,R2 without qualities"),
                 counts=counts, stages=stages, files=records, qc_receipt=dict(path=str(qc_dir/"qc.json"),sha256=digest(qc_dir/"qc.json")),
                 implementation=dict(native_sha256=digest(SOURCE), qc_sha256=digest(Path(__file__).with_name("fragment_whole_qc.py"))))
        (work/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
        os.rename(work,root)
        return m

class IndexLimit(Exception):
    """The exact matching set already exceeds the requested limit; no prefix is returned."""

    def __init__(self, *, matched_groups, matched_rows, max_groups, max_rows):
        self.matched_groups = matched_groups
        self.matched_rows = matched_rows
        self.max_groups = max_groups
        self.max_rows = max_rows
        super().__init__(f"global matches exceed limit: at least {matched_groups} sequence groups, {matched_rows} physical pairs")


def _library():
    lib=ct.CDLL(str(native(shared=True)))
    lib.hx_open.argtypes=[ct.c_char_p]; lib.hx_open.restype=ct.c_void_p
    lib.hx_close.argtypes=[ct.c_void_p]; lib.hx_close.restype=None
    lib.hx_error.argtypes=[]; lib.hx_error.restype=ct.c_char_p
    lib.hx_lookup.argtypes=[ct.c_void_p,ct.POINTER(ct.c_char_p),ct.c_size_t,ct.c_size_t,
                            ct.c_uint64,ct.c_uint64,ct.POINTER(ct.POINTER(ct.c_uint32)),
                            ct.POINTER(ct.c_size_t),ct.POINTER(ct.c_uint64)]
    lib.hx_lookup.restype=ct.c_int
    return lib


_EXPAND=tuple("".join("ACGT"[(i>>s)&3] for s in (6,4,2,0)) for i in range(256))
class WholeIndex:
    """Read-only exact canonical k-mer lookup over both mates of the complete admitted pool.

    The manifest and column lengths are checked on open. validate_index provides a full
    SHA-256 pass when attesting a new or copied index.
    """

    def __init__(self,index_dir):
        self.root=Path(index_dir).resolve()
        self.manifest=json.loads((self.root/"manifest.json").read_bytes())
        self._files={};self._views={};self._lock=threading.Lock()
        self._lib=None;self._ctx=None;self._db=None
        self.last_query_work={}
        try:
            if self.manifest["schema"] not in (SCHEMA, LEGACY) or set(self.manifest["files"])!=set(FILES):
                raise ValueError("Invalid whole-library index manifest")
            for name in FILES:
                p=self.root/name
                if p.stat().st_size != self.manifest["files"][name]["bytes"]:
                    raise ValueError(f"Invalid whole-library column: {name}")
            self._db=sqlite3.connect((self.root/"physical.sqlite").as_uri()+"?mode=ro&immutable=1",uri=True,
                                     check_same_thread=False)
            self._lib=_library()
            self._ctx=self._lib.hx_open(os.fsencode(self.root))
            if not self._ctx:raise ValueError(self._lib.hx_error().decode())
            for name in ("names.bin","name-offsets.u64","quality.bin","raw-tails.bin","sequences.bin","row-group.u32",
                         "member-offsets.u32","members.u32"):
                path=self.root/name
                if path.stat().st_size:
                    with path.open("rb") as f: data=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
                    self._files[name]=data
                else:data=b""
                fmt={"u32":"I","u64":"Q"}.get(path.suffix[1:],"B")
                self._views[name]=memoryview(data).cast(fmt)
        except BaseException:
            self.close()
            raise

    def close(self):
        if self._ctx:
            self._lib.hx_close(self._ctx);self._ctx=None
        if self._db is not None:self._db.close();self._db=None
        for view in self._views.values():view.release()
        self._views.clear()
        for data in self._files.values():data.close()
        self._files.clear()

    def __enter__(self):return self
    def __exit__(self,*exc):self.close()
    def __len__(self):return self.manifest["counts"]["analysis_ready"]
    def iter_groups(self):return iter(range(self.manifest["counts"]["sequence_groups"]))

    def _group(self, g):
        if type(g) is not int or not 0<=g<self.manifest["counts"]["sequence_groups"]:raise KeyError(g)

    def group_sequences(self,g):
        self._group(g)
        data=self._views["sequences.bin"]
        at=g*76
        return tuple("".join(_EXPAND[x] for x in data[i:i+38])[:150] for i in (at,at+38))

    def group_mate_sequence(self,g,mate):
        """Read one measured mate (0=R1, 1=R2), with the same PE150 decoder."""
        self._group(g)
        if type(mate) is not int or mate not in (0,1):raise ValueError('mate must be 0 or 1')
        at=g*76+mate*38
        return "".join(_EXPAND[x] for x in self._views['sequences.bin'][at:at+38])[:150]

    def group_size(self,g):
        self._group(g)
        offsets=self._views["member-offsets.u32"]
        return offsets[g+1]-offsets[g]

    def _members(self,g):
        self._group(g)
        offsets=self._views["member-offsets.u32"];members=self._views["members.u32"]
        for i in range(offsets[g],offsets[g+1]):yield members[i]

    def group_rows(self,g):
        seq=self.group_sequences(g)
        for i in self._members(g):yield self._row(i,seq)

    def group_ids(self,g):
        for i in self._members(g):yield self._id(i)

    def _id(self,i):
        offsets=self._views["name-offsets.u64"]
        return bytes(self._views["names.bin"][offsets[i]:offsets[i+1]]).decode()

    def iter_ids(self):
        for i in range(len(self)):yield self._id(i)

    def _row(self,i,seq=None):
        seq=seq or self.group_sequences(self._views["row-group.u32"][i])
        qualities=self._views["quality.bin"]
        start=i*300
        return PairObservation(self._id(i),*seq,bytes(qualities[start:start+150]).decode(),
                               bytes(qualities[start+150:start+300]).decode())

    def iter_rows(self):
        for i in range(len(self)):yield self._row(i)

    def disposition(self,pair_id):
        """Return the one-based raw ordinal and exclusion reason for any source ID."""
        row=self._db.execute("SELECT ordinal,category,kept FROM physical WHERE id=?",(pair_id,)).fetchone()
        if row is None:raise KeyError(pair_id)
        return dict(ordinal=row[0],category=CATEGORIES[row[1]],index=row[2])

    def _index(self,pair_id):
        i=self.disposition(pair_id)["index"]
        if i is None:raise KeyError(pair_id)
        return i

    def group_for_id(self, pair_id):
        return self._views["row-group.u32"][self._index(pair_id)]

    def get(self,pair_id):return self._row(self._index(pair_id))

    def get_raw(self,pair_id):
        """Reconstruct original mates, including any 151st base and its quality."""
        i=self._index(pair_id)
        row=self._row(i)
        s1,q1,s2,q2=(chr(x) if x else "" for x in self._views["raw-tails.bin"][i*4:i*4+4])
        seq1, seq2 = row.r1, row.r2
        if self.manifest["counts"].get("included_with_lowercase_prefix", 0):
            original = self._db.execute("SELECT mask FROM raw_case WHERE kept=?", (i,)).fetchone()
            if original:
                mask = original[0]
                bases = [b.lower() if mask[pos//8] & (1 << (pos%8)) else b
                         for pos, b in enumerate(seq1 + seq2)]
                seq1, seq2 = "".join(bases[:150]), "".join(bases[150:])
        return PairObservation(row.pair_id,seq1+s1,seq2+s2,row.q1+q1,row.q2+q2)

    def _lookup(self,sequences,k,max_groups,max_rows):
        if type(k) is not int or k<25:raise ValueError("k must be an integer >= 25")
        k = min(k,151)  # PE150 has no longer exact word even for an arbitrarily large k.
        for v in (max_groups,max_rows):
            if v is not None and (type(v) is not int or not 0<=v<=2**64-1):raise ValueError("invalid global limit")
        if isinstance(sequences,str):sequences=(sequences,)
        encoded=tuple(sorted({s.upper().encode("ascii") for s in sequences if len(s)>=k}))
        if any(b"\x00" in s for s in encoded):raise ValueError("NUL in query sequence")
        pointers=(ct.c_char_p*len(encoded))(*encoded)
        result=ct.POINTER(ct.c_uint32)();size=ct.c_size_t();work=(ct.c_uint64*4)()
        maximum=(1<<64)-1
        with self._lock:
            if not self._ctx:raise RuntimeError("index is closed")
            rc=self._lib.hx_lookup(self._ctx,pointers,len(encoded),k,
                                   maximum if max_groups is None else max_groups,
                                   maximum if max_rows is None else max_rows,ct.byref(result),ct.byref(size),work)
            if rc<0:raise ValueError(self._lib.hx_error().decode())
            self.last_query_work=dict(minimizers=work[0],postings_examined=work[1],groups_checked=work[2],
                                      matched_rows=work[3],matched_groups=size.value,complete=rc==0)
            if rc==1:raise IndexLimit(matched_groups=size.value,matched_rows=work[3],max_groups=max_groups,max_rows=max_rows)
            return result[:size.value] if size.value else []

    def lookup_groups(self,sequences,*,k=25,max_groups=None):
        return self._lookup(sequences,k,max_groups,None)

    def _matching_rows(self,sequences,k,max_rows):
        groups=self._lookup(sequences,k,None,max_rows)
        return sorted(i for g in groups for i in self._members(g))

    def lookup_ids(self,sequences,*,k=25,max_rows=None):
        return [self._id(i) for i in self._matching_rows(sequences,k,max_rows)]

    def lookup(self,sequences,*,k=25,max_rows=None):
        return [self._row(i) for i in self._matching_rows(sequences,k,max_rows)]


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    actions=parser.add_subparsers(dest="command",required=True)
    make=actions.add_parser("build");make.add_argument("r1");make.add_argument("r2");make.add_argument("index_dir")
    make.add_argument("--cutadapt",default="cutadapt")
    check=actions.add_parser("validate");check.add_argument("index_dir");check.add_argument("--r1");check.add_argument("--r2")
    args=parser.parse_args()
    if args.command=="build":m=build_index(args.r1,args.r2,args.index_dir,cutadapt=args.cutadapt)
    else:m=validate_index(args.index_dir,r1=args.r1,r2=args.r2)
    print(json.dumps(m["counts"],indent=2))
