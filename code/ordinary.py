"""Reproduce the rank test in ORDINARY.md using the pinned ecdata files.
The degrees and ranks come from the tables. This is an empirical test.
"""
import csv
import gzip
import json
from collections import Counter, defaultdict
from math import gcd, isqrt

from sample import delta, factors, v2
from sources import HERE, inputs

def invariants(a):
    b=a[0]**2+4*a[1]; c=a[0]*a[2]+2*a[3]; d=a[2]**2+4*a[4]
    return b*b-24*c,-b**3+36*b*c-216*d

def untwist(A,D):
    C,H=invariants(A)
    if C%D**2 or H%D**3:return
    C//=D**2; H//=D**3
    if C%2==0:return
    for a2 in (-1,0,1):
        b=1+4*a2
        x=b*b-C
        if x%24:continue
        c=x//24; y=-b**3+36*b*c-H
        if y%216:continue
        d=y//216; a3=c%2
        if (d-a3)%4:continue
        a=[1,a2,a3,(c-a3)//2,(d-a3)//4]
        assert invariants(a)==(C,H) and delta(*A)==D**6*delta(*a)
        return a

def predict(N,A):
    v=v2(N)
    if v not in (0,1,4,6):return 'other 2-exponent'
    a=A if v<=1 else untwist(A,-4 if v==4 else 8)
    if v==6 and a is None:
        a=untwist(A,-8)
    if not a or not a[0]%2:return 'no ordinary model'
    disc=delta(*a); h=v2(abs(disc)); u=disc>>h
    if disc>0 and isqrt(disc)**2==disc:return 'cyclic'
    status='ramified' if h%2 or u%4==3 else 'unramified'
    if not h%2 and u%8==1:status='scalar, real' if disc>0 else 'scalar, imaginary'
    # Root count in the residue field determines the split sign at 2.
    a2=2-sum((y*y+a[0]*x*y+a[2]*y-x**3-a[1]*x*x-a[3]*x-a[4])%2==0
             for x in (0,1) for y in (0,1))
    assert abs(a2)==1
    gain=(v2(h)-int(h%2==0 and a2<0) if h else 0) if v<=1 else (
           3*(v//2)-4+v2(h) if h else 3*(v//2)-2)
    assert gain>=0
    D=delta(*A); c4,c6=invariants(A)
    ff=factors(N)
    for p,j in ff.items():
        if p==2 or j!=1:continue
        z=D; l=0
        while z%p==0:z//=p;l+=1
        assert l>0 and c4%p and c6%p
        if l%2:continue
        e,f=v2(l),v2(p-1)
        # w in the 2^k powers iff w^((p-1)/2^k)=1 for k<=f.
        w=z*pow(c4,-3,p)%p
        k=max(j for j in range(min(e,f)+1) if pow(w,(p-1)>>j,p)==1)
        split=pow(-c6,(p-1)//2,p)==1
        b=e+k-1+int(split and k<f)
        assert b>=0
        gain+=b
    extra=0
    for p,j in ff.items():
        if p==2 or j==1:continue
        if p==3:
            continue
        z=D;l=0
        while z%p==0:z//=p;l+=1
        assert j==2
        if c4**3%p**l:
            typ='potentially multiplicative'
            value=v2(p*p-1)-1
        else:
            typ=12//gcd(12,l)
            if typ==2:
                continue
            assert typ in (3,4,6)
            sign=1 if p%typ==1 else -1
            assert (p-sign)%typ==0
            value=v2(p-sign)-1
        extra+=value
    cost = int(extra>0 and D<0 and isqrt(-D)**2==-D and (v>1 or h>0))
    return status, v<=1, len(ff)-1+gain+extra-cost


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    with gzip.open(HERE/'certificate.csv.gz','rt',encoding='ascii') as stream:
        rows=csv.reader(stream)
        next(rows)
        models={l:(int(n),int(r),int(t),int(m)) for l,n,b,k,r,t,m,v,s in rows}
    assert len(models)==356940
    stats=defaultdict(Counter)
    for source in inputs():
        with source.open(encoding='ascii') as stream:
            for line in stream:
                n,b,k,A,r,t=line.split()
                label=n+b+k
                if label not in models:continue
                N,R,T,m=models.pop(label)
                assert (int(n),int(r),int(t))==(N,R,T)
                if T%2==0:continue
                result=predict(N,json.loads(A))
                if isinstance(result,str):continue
                group,direct,gain=result
                gap=v2(m)-R
                assert gap>=gain>=1,(label,gap,gain)
                for name in (group,'total'):
                    stats[name].update(rows=1,direct=int(direct),tight=int(gap==gain))
        print(source.name,stats['total']['rows'],flush=True)
    assert not models and stats['total']['rows']==136730
    print(json.dumps(stats,indent=2,sort_keys=True))
    assert dict(stats)==json.loads((HERE/'ordinary.json').read_text())


if __name__=='__main__':
    main()
