"""Regenerate the finite certificate from the 100 pinned upstream files."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
from sources import CACHE, HERE, get, manifest
from sample import spf, v2
import json, gzip

def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')

def checkpoint(path,b):
    tmp=path.with_suffix('.tmp')
    tmp.write_bytes(b)
    tmp.replace(path)

def block(k):
    tag=f'{k*10000:05d}-{(k+1)*10000-1:05d}'
    cf,df=(get(files[name+'.'+tag]) for name in ('allcurves','alldegphi'))
    path=CACHE/('rows.'+tag+'.csv')
    lines=[]
    nrows=0
    with cf.open() as curves, df.open() as degrees:
        for c,d in zip(curves,degrees,strict=True):
            C,D=c.split(),d.split()
            assert C[:4]==D[:4] and len(C)==6 and len(D)==5
            N,b,i,A,r,t=C
            nrows+=1
            assert int(N)//10000==k
            if int(r)<2 or spf[int(N)]==int(N):continue
            m=int(D[4])
            val=v2(m)
            lines.append(f'{N}{b}{i},{N},{b},{i},{r},{t},{m},{val},{val-int(r)}\n')
    checkpoint(path,''.join(lines).encode('ascii'))
    return path,nrows,len(lines)

if __name__=='__main__':
    if not __debug__: raise SystemExit('Run with assertions enabled.')
    CACHE.mkdir(exist_ok=True,parents=True)
    files={item['name']:item for item in manifest()}
    assert len(files)==100
    start=now()
    def update(stage,i):
        checkpoint(CACHE/'rebuild.json',json.dumps(dict(started=start,updated=now(),stage=stage,
                   status='complete' if stage=='verified' else 'running',done=i,total=50)).encode())
    paths=[]
    total=0
    update('download and join',0)
    with ThreadPoolExecutor(4) as pool:
        for i,(path,count,size) in enumerate(pool.map(block,range(50)),1):
            paths.append(path)
            total+=count
            line=f'{now()} {i}/50 {path.name} {count} curves, {size} selected'
            print(line,flush=True)
            with (CACHE/'rebuild.log').open('a') as log: print(line,file=log)
            update('download and join',i)
    raw=b'label,conductor,class,curve,rank,torsion_order,modular_degree,v2_degree,slack\n'
    raw+=b''.join(p.read_bytes() for p in paths)
    assert total==3064705 and raw==gzip.decompress((HERE/'certificate.csv.gz').read_bytes())
    print('Verified',total,'input rows, SHA-256',sha256(raw).hexdigest())
    update('verified',50)
