"""Collect PARI rank intervals and normalized-degree screens at prime squares."""
from sources import CODE, HERE,CACHE
from sample import v2
import subprocess,json,sys
from collections import Counter

def collect(lines):
    rows=[]
    for line in lines:
        p,k,A,R,m=json.loads(line)
        lo,hi,s=R
        assert (hi>=2)==(m>0)
        rows.append([p,k,A,lo,hi,s,m,v2(m)-hi if m else None])
    return rows

def main():
    from square import search
    output=[]
    for suffix,lo,hi in [('',709,10000),('2',10001,80000)]:
        models=search(lo,hi)
        program='V='+json.dumps(models)+';\n'+(CODE/'square.gp').read_text()
        proc=subprocess.run([sys.argv[1],'-q','-f'],input=program,capture_output=True,text=True,check=True)
        print(proc.stderr,flush=True)
        lines=proc.stdout.splitlines()
        found=collect(lines)
        assert models==[x[:3] for x in found]
        print(lo,hi,len(found),flush=True)
        output.extend(found)
    assert len(output)==204
    print(Counter(tuple(z[3:5]) for z in output),min(z[-1] for z in output if z[-2]))
    (HERE/'squares.json').write_text('[\n'+',\n'.join(json.dumps(x) for x in output)+'\n]\n',newline='\n')
if __name__=='__main__': main()
