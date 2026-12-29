"""Elementary upper bounds on the ranks of the 2-class groups of the equality cubics."""
from math import gcd, isqrt
from itertools import chain
import json
from sources import CACHE,HERE
from sample import spf,delta,v2

# Smaller generators found by PARI polredabs. Verify every change in Z[x]/g.
# Each entry gives the coefficients of the new monic cubic g and the old
# generator as a polynomial in its root (constant term first).
REDUCE = {
    32009: ((-1,-20,-1), (15,-4,-1)),
    -45131: ((-1,21,-26), (-122,-2,-9)),
    -64399: ((0,19,-37), (-165,-22,-13)),
    93281: ((-1,-34,-39), (89,9,-4)),
}

def substitute(old,new,t):
    def mul(a,b):
        z=[0]*5
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                z[i+j]+=x*y
        for i in (4,3):
            for k,c in enumerate(new,1):
                z[i-k]-=c*z[i]
        return z[:3]
    w=[1,0,0]
    for c in old:
        w=mul(w,t)
        w[0]+=c
    assert w==[0,0,0]

def bound(A, disc, target, extra=0, radius=32):
    a1,a2,a3,a4,a6=A
    assert a1==a3==0 and disc==delta(*A) and disc%16==0
    d=disc//16
    assert spf[abs(d)]==abs(d) or (d==163**2 and a2==-1 and a4==-54 and a6==169)
    # A monic cubic without a root modulo one prime is irreducible.
    assert any(all((u**3+a2*u*u+a4*u+a6)%p for u in range(p))
               for p in range(2,101) if spf[p]==p)
    if d in REDUCE and abs(a4)>600:
        new,t=REDUCE[d]
        substitute((a2,a4,a6),new,t)
        a2,a4,a6=new
        assert delta(0,a2,0,a4,a6)==disc
    f=lambda u,v: u**3+a2*u*u*v+a4*u*v*v+a6*v**3
    # round UP on purpose. pi > 3.
    B=((isqrt(abs(d))+1)*(6 if d>0 else 8)+26)//27
    cutoff=B+extra
    primes=[p for p in range(2,cutoff+1) if spf[p]==p]
    assert all(d%p for p in primes)
    columns={}
    rows={}
    def add(n):
        while n:
            pos=n.bit_length()-1
            if pos not in rows:
                rows[pos]=n
                return
            n^=rows[pos]
    for p in primes:
        roots=[u for u in range(p) if f(u,1)%p==0]
        for r in roots: columns[p,r]=1<<len(columns)
        if len(roots)==3: add(sum(columns[p,r] for r in roots))
    for k in range(1,radius+1):
        for u,v in chain(((i,k) for i in range(-k,k+1)),((i,j) for i in (-k,k) for j in range(1,k))):
            if gcd(u,v)!=1: continue
            n=abs(f(u,v))
            relation=0
            for p in primes:
                if n%p: continue
                bit=columns[p,u*pow(v,-1,p)%p]
                while n%p==0:
                    n//=p
                    relation^=bit
                if n==1: break
            if n==1: add(relation)
        if len(columns)-len(rows)<=target: break
    return B,cutoff,len(columns),len(rows),len(columns)-len(rows),k

def main():
    V=json.loads((CACHE/'equality.gp').read_text().strip()[2:-1])
    out=[]
    for name,A,r,m,disc in V:
        real=int(disc>0)
        bonus=int(disc==16*163**2)
        target=r-1-real+bonus
        result=bound(A,disc,target)
        if result[4]>target: result=bound(A,disc,target,0,100)
        assert result[4]<=target and v2(m)==r, (name,result,target)
        out.append([name,A,r,m,disc,*result,1+real+result[4]-bonus])
    print(len(out),'curves,',sum(row[-1]<=row[2] for row in out),'proved via relations')
    assert len(out)==167
    result = '[\n'+',\n'.join(json.dumps(x) for x in out)+'\n]\n'
    (HERE/'cubics.json').write_text(result,newline='\n')
if __name__=='__main__':
    main()
