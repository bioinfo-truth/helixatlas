import gzip, hashlib, json, random, subprocess, tempfile
from pathlib import Path
from collections import Counter
import itertools
refs = [('MG1363','AM406671',2529478),('SK11','CP000425',2438589)]
manifest = {}
for strain, acc, size in refs:
    raw = Path(f'audit/{acc}.fa').read_bytes()
    lines = raw.splitlines()
    assert len([s for s in lines if s.startswith(b'>')]) == 1 and acc.encode()+b'.1' in lines[0] and strain.encode() in lines[0]
    assert sum(map(len,lines[1:])) == size
    manifest[acc+'.1'] = hashlib.sha256(raw).hexdigest()
for sample, counts, seed in [('S01',(100,0),1001),('S02',(150,50),2001)]:
    pool = []
    with tempfile.TemporaryDirectory(dir='audit') as tmp:
        for i, ((strain,acc,_),n) in enumerate(zip(refs,counts)):
            if not n: continue
            paths = [Path(tmp)/f'{i}-{m}' for m in (1,2)]
            subprocess.run(['audit/wgsim-bin','-N',str(n),'-1','150','-2','150','-d','400','-s','30','-r','0','-e','0','-S',str(seed+i),'audit/'+acc+'.fa',*paths],stdout=subprocess.DEVNULL,check=True)
            mates=[p.read_bytes().decode().splitlines() for p in paths]
            assert all(len(a)==4*n for a in mates)
            for j in range(0,4*n,4):
                a,b=(m[j:j+4] for m in mates)
                assert a[0][:-2]==b[0][:-2] and a[0].endswith('/1') and b[0].endswith('/2')
                pool.append((strain,a,b))
    random.Random(seed+7).shuffle(pool)
    outputs=[[] for _ in range(2)]
    truth=['pair_id\tsource']
    for j,(strain,*pair) in enumerate(pool):
        name=f'{sample}_{j:05d}'
        truth.append(name+'\t'+strain)
        for m,rec in enumerate(pair):
            assert len(rec[1])==len(rec[3])==150
            outputs[m].extend(['@'+name+'/'+str(m+1),rec[1],'+',rec[3]])
    files=[]
    for m,rows in enumerate(outputs,1):
        p=Path(f'blind/{sample}_R{m}.fq')
        p.write_text('\n'.join(rows)+'\n')
        files.append(p)
    key=Path(f'audit/{sample}.tsv')
    key.write_text('\n'.join(truth)+'\n')
    ids=[row.split('\t')[0] for row in key.read_text().splitlines()[1:]]
    assert len(set(ids))==len(ids)==sum(counts)
    for m,p in enumerate(files,1):
        assert p.read_text().splitlines()[::4]==['@'+x+'/'+str(m) for x in ids]
    assert Counter(row.split('\t')[1] for row in key.read_text().splitlines()[1:])==Counter({r[0]:n for r,n in zip(refs,counts) if n})
    manifest[sample]={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in files+[key]}
Path('audit/sha256.json').write_text(json.dumps(manifest,indent=2)+'\n')
