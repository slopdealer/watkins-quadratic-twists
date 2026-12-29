"""Try to increase rank by one while paying only one factor of two in the degree."""
from sources import CODE, CACHE, HERE, inputs
from sample import spf, v2
import json
import subprocess,sys
from collections import Counter

def main():
    V=[]
    for path in list(inputs(True)):
        if not path.name.startswith('allcurves') or int(path.name.split('.')[1].split('-')[0])>=50000:
            continue
        degree=path.with_name(path.name.replace('allcurves','alldegphi'))
        with path.open() as curves,degree.open() as degrees:
            for row,match in zip(curves,degrees,strict=True):
                n,b,k,ai,r,t=row.split()
                assert [n,b,k,ai]==match.split()[:4]
                m=int(match.split()[4])
                n,r=int(n),int(r)
                if t!='1' or k!='1' or not r or v2(m)!=r: continue
                if spf[n]==n or (n%4==0 and spf[n//4]==n//4 and n>8):
                    V.append([n,b,json.loads(ai),r,m])
    print('Seeds',len(V),flush=True)
    code='V='+json.dumps(V,separators=(',',':'))+';\n'+(CODE/'inert.gp').read_text()
    proc=subprocess.run([sys.argv[1],'-q','-f'],input=code,capture_output=True,text=True,check=True)
    print(proc.stderr)
    rows=[json.loads(l) for l in proc.stdout.splitlines()]
    assert len(rows)==len(V)
    counts=Counter()
    full=[]
    for base,res in zip(V,rows,strict=True):
        n,b,A,r,m=base
        q,ap,N,lo,hi,real=res
        assert q%4==3 and ap%2 and n*q*q==N>500000
        gap=v2(m*(q-1)*((q+1)**2-ap*ap))-hi
        counts[(r,lo,hi,gap)]+=1
        full.append(base+res+[gap])
    print(counts)
    print('at risk',sum(x[-1]<=0 for x in full),'near',sum(x[-1]==1 and x[-4]>=2 for x in full))
    (HERE/'inert.json').write_text('[\n'+',\n'.join(json.dumps(x) for x in full)+'\n]\n',newline='\n')
if __name__=='__main__': main()
