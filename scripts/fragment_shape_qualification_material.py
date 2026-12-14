"""Verify an archived PE150 input, calibrate the inference-excluded ID fold and freeze the runner manifest."""
from argparse import ArgumentParser
import csv
import hashlib
from itertools import islice
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zlib import crc32

from scripts.fragment_real_fastq import fastq_pairs, quantiles
from scripts.fragment_whole_runstate import digest, read_json, write_json


def prepare(root, stage, panel):
    root,stage,panel=(Path(p).resolve() for p in (root,stage,panel))
    protocol=root/'protocol'
    entries=list(csv.DictReader((protocol/'ena.tsv').open(),delimiter='\t'))
    if len(entries)!=1:raise ValueError('Expected one independently frozen run')
    ena=entries[0];run=ena['run_accession'];pairs=int(ena['read_count'])//2
    if ena['library_layout']!='PAIRED' or int(ena['read_count'])%2 or int(ena['base_count'])!=302*pairs:
        raise ValueError('Not the frozen 151+151 paired input')
    rawdir=root/'raw'/run
    rows=[]
    for url,md5,size in zip(ena['fastq_ftp'].split(';'),ena['fastq_md5'].split(';'),ena['fastq_bytes'].split(';'),strict=True):
        p=rawdir/url.split('/')[-1]
        if p.stat().st_size!=int(size):raise ValueError(f'FASTQ byte size failed: {p}')
        with p.open('rb') as f:actual=hashlib.file_digest(f,'md5').hexdigest()
        if actual!=md5:raise ValueError(f'Archive MD5 mismatch: {p}')
        rows.append(dict(path=str(p),bytes=p.stat().st_size,md5=actual,sha256=digest(p)))
    sys.path.insert(0,str(stage/'metadata'))
    from mock_reference_calibration import mapped_pairs, recipe
    with panel.open('rb') as f:
        members={line[1:].split(b'|')[0].decode() for line in f if line.startswith(b'>')}
    expected=set(recipe('ERR14788580'))  # Published recipe sheet 2: 24 cultured community members.
    if members!=expected:raise ValueError('Public reference panel does not match all 24 recipe members')
    with TemporaryDirectory(dir=root) as temp:
        mates=[Path(temp)/f'calibration-{i}.fastq' for i in (1,2)]
        selected=examined=0
        with mates[0].open('w') as r1, mates[1].open('w') as r2:
            for record in islice(fastq_pairs(*(Path(entry['path']) for entry in rows)),180000):
                examined+=1
                if crc32(record.pair_id.encode())%8:continue
                if (len(record.r1),len(record.r2)) not in {(150,150),(151,151)}:continue
                for fp,seq,quality in ((r1,record.r1,record.q1),(r2,record.r2,record.q2)):
                    fp.write(f'@{record.pair_id}\n{seq[:150]}\n+\n{quality[:150]}\n')
                selected+=1
        if examined!=180000:raise ValueError('Incomplete frozen calibration prefix')
        lengths=[length for _,_,_,length in mapped_pairs(panel,mates,2)]
        if len(lengths)<100:raise ValueError('Insufficient withheld independent PE150 calibrators')
    percentiles=quantiles(lengths)
    calibration=root/'calibration.json'
    calibration_data=dict(run=run,calibration_pairs=selected,proper_pairs_mapq30=len(lengths),
                          examined_prefix_pairs=examined,insert_p05_p50_p95=percentiles,
                          minimum_insert=max(150,percentiles[0]-10),maximum_insert=percentiles[2]+10,
                          excluded_from_all_predictions='CRC32 physical ID modulo 8 == 0',
                          reference_sha256=digest(panel),mapper_sha256=digest(stage/'tools/minimap2-2.30/minimap2'))
    libraries=root/'libraries.json'
    sample=dict(id=run,r1=rows[0]['path'],r2=rows[1]['path'],minimum_insert=calibration_data['minimum_insert'],
                maximum_insert=calibration_data['maximum_insert'],calibration_source=str(calibration))
    for p,v in ((calibration,calibration_data),(libraries,dict(samples=[sample]))):
        if p.exists() and read_json(p)!=v:raise ValueError(f'Pre-existing material differs: {p}')
        write_json(p,v)
    ready=dict(status='ready',run=run,sample_alias=ena['sample_alias'],experiment=ena['experiment_accession'],
               sample=ena['sample_accession'],study=ena['study_accession'],ena_raw_pairs=pairs,raw_mates=rows,
               pe='Both 151-bp mates clipped to 150 as on development library',published_panel_members=len(members),
               reference=str(panel),reference_sha256=digest(panel),calibration_sha256=digest(calibration),
               libraries_sha256=digest(libraries),protocol_sha256=digest(protocol/'library-lock.md'),
               ena_sha256=digest(protocol/'ena.tsv'),preparer_sha256=digest(__file__),
               independent_scope='New experiment/library prepared in a different facility; shared study, recipe and strain panel')
    if (root/'ready.json').exists() and read_json(root/'ready.json')!=ready:
        raise ValueError('Pre-existing readiness receipt differs')
    write_json(root/'ready.json',ready)
    return ready


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    for field in ('root','stage','panel'):p.add_argument(field,type=Path)
    result=prepare(**vars(p.parse_args()))
    print(result['run'],result['status'])
