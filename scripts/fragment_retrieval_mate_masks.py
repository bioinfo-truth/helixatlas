"""Partition a complete sequence-group query by which measured mates hit its scope."""
from array import array
import ctypes as ct
from functools import lru_cache
import hashlib
import os
from pathlib import Path
import subprocess
from tempfile import gettempdir

from scripts.fragment_whole_qc import locked
from scripts.fragment_whole_index import WholeIndex


SOURCE = Path(__file__).with_suffix('.cpp')
COLUMN_SOURCE = SOURCE.with_name('fragment_whole_index.cpp')


@lru_cache(maxsize=1)
def native_masks():
    identity = hashlib.sha256(SOURCE.read_bytes() + COLUMN_SOURCE.read_bytes()).hexdigest()
    cache = Path(gettempdir())/f'helixatlas-cloud-masks-{os.getuid()}'
    cache.mkdir(exist_ok=True)
    binary = cache/(identity+'.so')
    with locked(cache/'compile.lock'):
        if not binary.exists():
            temp = binary.with_suffix('.tmp')
            subprocess.run([os.environ.get('CXX','c++'), '-std=c++17','-O3','-shared','-fPIC',
                            str(SOURCE),'-lsqlite3','-lz','-o',str(temp)],check=True)
            temp.replace(binary)
    library = ct.CDLL(str(binary))
    library.hx_cloud_mate_masks.argtypes = [ct.c_char_p, ct.POINTER(ct.c_char_p), ct.c_size_t,
                                           ct.POINTER(ct.c_uint32), ct.c_size_t, ct.POINTER(ct.c_ubyte)]
    library.hx_cloud_mate_masks.restype = ct.c_int
    library.hx_error.restype = ct.c_char_p
    return library


def lookup_group_masks(index, sequences):
    """Return every any-mate exact 38-mer group and one measured mask (1/2/3) per group."""
    seqs = tuple(sorted({s.upper() for s in sequences if len(s) >= 38}))
    groups = index.lookup_groups(seqs,k=38,max_groups=None)
    if not groups:
        return groups, b''
    if isinstance(index,WholeIndex):
        native = native_masks()
        encoded = [s.encode('ascii') for s in seqs]
        pointers = (ct.c_char_p * len(encoded))(*encoded)
        values = array('I',groups)
        group_ids = (ct.c_uint32 * len(values)).from_buffer(values)
        masks = (ct.c_ubyte * len(values))()
        status = native.hx_cloud_mate_masks(os.fsencode(index.root/'sequences.bin'), pointers,
                                            len(encoded),group_ids,len(values),masks)
        if status:
            raise ValueError(native.hx_error().decode())
        return groups, bytes(masks)
    from pilot import reverse_complement
    words = {strand[pos:pos+38] for seq in seqs for strand in (seq,reverse_complement(seq))
             for pos in range(len(strand)-37) if set(strand[pos:pos+38]) <= set('ACGT')}
    masks = bytearray()
    for group in groups:
        mask = 0
        for i,raw in enumerate(index.group_sequences(group)):
            if any(raw[pos:pos+38] in words for pos in range(len(raw)-37)):
                mask |= 1 << i
        if not mask:
            raise ValueError('Group query and per-mate contacts disagree')
        masks.append(mask)
    return groups, bytes(masks)
