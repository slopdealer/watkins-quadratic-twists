"""Evaluate the six composite conductors, one GP process at a time."""
import json
import sys
import subprocess
from datetime import datetime, timezone
from sources import CODE, CACHE,HERE

def save(path,data):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,indent=2)+'\n',newline='\n')
    tmp.replace(path)

def utc():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')

levels=[556838,614066,709111,723211,773926,787882]
file=HERE/'rank4.json'
results=json.loads(file.read_text()) if file.exists() and '--rerun' not in sys.argv else {}
started=utc()
CACHE.mkdir(exist_ok=True,parents=True)
def status(stage,done=False):
    save(CACHE/'rank4-status.json',dict(stage=stage,status='done' if done else 'running',
         started=started,updated=utc(),done=len(results),total=len(levels)))
for n in levels:
    if str(n) in results: continue
    status(str(n))
    data=f'only={n};\n'+(CODE/'rank4.gp').read_text()
    r=subprocess.run([sys.argv[1],'-q','-f'],input=data,text=True,capture_output=True,check=True)
    if not r.stdout.strip(): raise ValueError(r.stderr)
    row=json.loads(r.stdout)
    assert row[1]==n and row[2:4]==[4,4] and row[4]>0
    results[str(n)]=row
    save(file,results)
    line=f'{utc()} {len(results)}/{len(levels)} {row}'
    print(line,flush=True)
    with (CACHE/'rank4.log').open('a') as log:
        print(line,file=log)
    status(str(n))
status('complete',True)
