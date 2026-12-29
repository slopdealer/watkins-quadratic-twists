"""Cross-check every sharp row in the separate pinned optimality/Manin files."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from urllib.request import urlopen
from sources import CACHE,HERE,manifest
import json

def read(item):
    url=item['url'].replace('allcurves','opt_man')
    path=CACHE/url.split('/')[-1]
    if not path.exists():
        for attempt in range(3):
            try:
                with urlopen(url,timeout=22) as r:
                    content=r.read()
                tmp=path.with_suffix(path.suffix+'.tmp')
                tmp.write_bytes(content)
                tmp.replace(path)
                break
            except Exception:
                if attempt==2: raise
    return path

def main():
    CACHE.mkdir(parents=True,exist_ok=True)
    rows=json.loads((HERE/'cubics.json').read_text())
    expected=json.loads((HERE/"manin.json").read_text())
    targets={z[0]:z[1] for z in rows}
    blocks={int(''.join(c for c in label[:-1] if c.isdigit()))//10000 for label in targets}
    files=[f for f in manifest() if f['name'].startswith('allcurves') and
           int(f['name'].split('.')[1].split('-')[0])//10000 in blocks]
    records={}
    with ThreadPoolExecutor(5) as pool:
        for path in pool.map(read,files):
            labels=[]
            for line in path.open():
                n,b,k,A,opt,c=line.split()
                key=n+b+k
                if key in targets:
                    assert targets.pop(key)==json.loads(A)
                    assert (opt,c)==('1','1'),(key,opt,c)
                    labels.append(key)
            records[path.name]=[sha256(path.read_bytes()).hexdigest(),labels]
            assert records[path.name]==expected[path.name]
            print(path.name,len(labels),flush=True)
    assert not targets
    (HERE/'manin.json').write_text(json.dumps(records,indent=2)+'\n',newline='\n')

if __name__=='__main__':
    main()
