import gzip
import json
from pathlib import Path
import random
import shutil
import tempfile
import unittest
from unittest.mock import patch
from zlib import crc32

from pilot import reverse_complement
from scripts.fragment_whole_index import IndexLimit, WholeIndex, build_index, validate_index
from scripts.fragment_whole_qc import adapter_settings, describe


def selected_id(prefix, *, calibration=False):
    return next(f"{prefix}-{i}" for i in range(128) if (crc32(f"{prefix}-{i}".encode())%8==0)==calibration)


@unittest.skipUnless(shutil.which("c++"), "native index requires a C++17 compiler")
class WholeLibraryIndexTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.folder=Path(self.temp.name)
        rng=random.Random(522)
        dna=lambda n: "".join(rng.choices("ACGT",k=n))
        self.id_a=selected_id("left");self.id_b=selected_id("copy")
        self.left,self.right=dna(150),dna(150)
        self.records=[(self.id_a,self.left+"G",self.right+"C","I"),(self.id_b,self.left,self.right,"J")]
        self.records.extend((selected_id(f"n-{i}"),dna(150),dna(150),"H") for i in range(7))
        self.records.append((selected_id("rc"),reverse_complement(self.right[10:50])+dna(110),dna(150),"G"))
        self.records.append((selected_id("amb"),"N"+self.left[1:],self.right,"I"))
        self.records.append((selected_id("hold",calibration=True),self.left,self.right,"I"))
        self.records.append((selected_id("short"),self.left[:-1],self.right[:-1],"I"))
        self.records.append((selected_id("contamination"),self.left[:12]+"AGATCGGAAGAGCACACGTCTGAAC"+self.left[37:],self.right,"I"))

    def build(self):
        raw=[self.folder/f"r{i}.fastq.gz" for i in (1,2)]
        dest=self.folder/"index"
        qc_dir=self.folder/"index.qc";qc_dir.mkdir()
        for j,p in enumerate(raw,1):
            with gzip.open(p,"wt") as source,(qc_dir/f"trimmed-{j}.fastq").open("w") as trimmed:
                for record in self.records:
                    name,seq,q=record[0],record[j],record[3]
                    for out,s in [(source,seq),(trimmed,seq[:150])]:
                        out.write(f"@{name}/{j}\n{s}\n+\n{q*len(s)}\n")
        (qc_dir/"qc.json").write_text("{}")
        mock=dict(settings=dict(inputs=[describe(p) for p in raw], **adapter_settings("5.2")),stages={},input_pairs=len(self.records))
        with patch("scripts.fragment_whole_index.prepare_qc",return_value=mock):
            m=build_index(*raw,dest,cutadapt="cutadapt")
        return raw,dest,m

    def test_strands_memberships_limits_and_raw_quality(self):
        raw,dest,m=self.build()
        counts=m["counts"]
        self.assertEqual([counts[k] for k in ("input_pairs","analysis_ready","sequence_groups","short_pairs","unsupported_length","calibration_hash","uncallable_after_hash_filter")],[14,10,9,1,1,1,1])
        self.assertEqual(validate_index(dest,r1=raw[0],r2=raw[1]),m)
        with WholeIndex(dest) as ix:
            available=list(ix.iter_rows())
            self.assertEqual(list(ix.iter_ids()),[r.pair_id for r in available])
            self.assertEqual(ix.get_raw(self.id_a).q1,"I"*151)
            self.assertEqual(ix.get_raw(self.id_a).r2,self.right+"C")
            self.assertEqual(ix.get(self.id_b).q1,"J"*150)
            self.assertEqual(ix.disposition(self.records[-1][0])["category"],"short_pairs")
            with self.assertRaises(KeyError):ix.get(self.records[-1][0])
            with self.assertRaises(KeyError):ix.get("missing")
            for k in (25,38,101,150,151):
                query=[self.left[-k:],reverse_complement(self.right[:k]),"N"*17+self.right[10:50]]
                words={s[i:i+k] for s in query for i in range(len(s)-k+1) if set(s[i:i+k])<=set("ACGT")}
                expected=[r.pair_id for r in available if any(w in s or reverse_complement(w) in s
                          for w in words for s in (r.r1,r.r2))]
                self.assertEqual(ix.lookup_ids(query,k=k),expected)
            g,=ix.lookup_groups([self.left],k=150,max_groups=1)
            self.assertEqual(ix.group_size(g),2)
            self.assertEqual(list(ix.group_ids(g)),[self.id_a,self.id_b])
            self.assertEqual([r.q1[0] for r in ix.group_rows(g)],["I","J"])
            self.assertEqual(ix.last_query_work["matched_groups"],1)
            with self.assertRaises(IndexLimit):ix.lookup(self.left,k=150,max_rows=1)
            with self.assertRaises(IndexLimit):ix.lookup_groups(self.left,k=150,max_groups=0)
            with self.assertRaises(ValueError):ix.lookup(self.left,k=24)
        (dest/"postings.u32").write_bytes(b"bad")
        with self.assertRaisesRegex(ValueError,"Changed"):validate_index(dest)

    def test_lowercase_prefixes_grouped_and_raw_retrieval_reversible(self):
        self.records=[(self.id_a,self.left+"G",self.right+"C","I"),
                      (self.id_b,self.left.lower()+"g",self.right.lower()+"c","J")]
        raw,dest,m=self.build()
        self.assertEqual(m["counts"]["sequence_groups"],1)
        self.assertEqual(m["counts"]["included_with_lowercase_prefix"],1)
        with WholeIndex(dest) as ix:
            self.assertEqual(ix.get(self.id_b).r1,self.left)
            self.assertEqual(ix.get_raw(self.id_b).r2,self.right.lower()+"c")
            self.assertEqual(ix.lookup_ids(self.right.lower(),k=150),[self.id_a,self.id_b])
        with patch("scripts.fragment_whole_index.cutadapt_version",return_value="other"):
            with self.assertRaisesRegex(ValueError,"QC settings"):
                build_index(*raw,dest,cutadapt="another version")
        old_implementation=m["implementation"].copy()
        m["implementation"]["qc_sha256"]="different"
        (dest/"manifest.json").write_text(json.dumps(m))
        with self.assertRaisesRegex(ValueError,"implementation changed"):
            validate_index(dest)
        m["implementation"]=old_implementation
        m["schema"]="helixatlas-whole-PE150-v1"
        (dest/"manifest.json").write_text(json.dumps(m))
        with self.assertRaisesRegex(ValueError,"schema"):
            validate_index(dest)

    def test_all_pairs_excluded_and_empty_lookup(self):
        self.records=self.records[-3:]
        _,dest,m=self.build()
        with WholeIndex(dest) as ix:
            self.assertEqual(len(ix),0);self.assertEqual(ix.lookup([self.left]),[])
            self.assertEqual(m["counts"]["input_pairs"],3)
            self.assertEqual(list(ix.iter_rows()),[])

    def test_repeated_physical_id_fails_before_publication(self):
        self.records.append(self.records[0])
        with self.assertRaises(Exception):self.build()
        self.assertFalse((self.folder/"index"/"manifest.json").exists())
