"""Exact cubic descent for six rank-four curves. Python 3.11, standard library.
Run with no arguments. See RANK4-TWISTS.md for the parity bound on every twist.
"""
from itertools import chain
from fractions import Fraction
from math import gcd, isqrt, prod
import json
from cubic import substitute
from ranks import check_points
from sample import delta, v2, spf
from sources import HERE


# Key N. Value (g2,g1,g0), numerator of theta in 1,y,y^2, denominator,
# field discriminant. y is a root of the reduced cubic g.
fields={556838:((0,34,-67),(-23,-1,-1),1,-278419),
        614066:((-1,-108,-44),(78,-5,-1),4,307033),
        709111:((0,-44,-212),(28,-8,-1),1,-218188),
        723211:((-1,-89,491),(-2,2,0),1,-2892844),
        773926:((-1,168,412),(-112,4,-1),1,-386963),
        787882:((-1,72,-4),(-48,0,-1),1,-92692)}


def factors(n):
    out={}
    for p in range(2,isqrt(n)+1):
        while n%p==0:
            out[p]=out.get(p,0)+1
            n//=p
        if n==1: break
    if n!=1:out[n]=1
    return out


def binary(g,u,v=1):
    a,b,c=g
    return u**3+a*u*u*v+b*u*v*v+c*v**3


def at_two(g,d,disc,good):
    """Roots mod 2^40 give 36 correct bits by Hensel's lemma."""
    a,b,c=g
    if good:
        # Tame totally ramified cubic from the Newton polygon of the original f.
        assert v2(abs(d))==2
        return "cubic",[]
    odd=disc>>v2(abs(disc))
    assert v2(abs(disc))%2==0 and v2(abs(d))==(2 if odd%4==3 else 0)
    kind={1:"split",5:"unram",3:"ram",7:"ram"}[odd%8]
    roots=[0]
    for i in range(40):
        roots=[r for t in roots for r in (t,t+(1<<i)) if binary(g,r)%(2<<i)==0]
    assert all((3*r*r+2*a*r+b)%32 for r in roots)
    roots=sorted({r%(1<<36) for r in roots})
    assert len(roots)==(3 if kind=="split" else 1)
    return kind,roots


def class_bound(g,d,kind,roots2,target,radius=140):
    # The bound is an upper bound, using pi > 3.
    B=((isqrt(abs(d))+1)*(6 if d>0 else 8)+26)//27
    primes=[p for p in range(3,B+1) if spf[p]==p]
    cols={}
    rows={}
    def add(m):
        while m:
            k=m.bit_length()-1
            if k not in rows:
                rows[k]=m
                return
            m^=rows[k]
    # One bit for each linear prime except at two. At two we take the
    # quotient by the principal relation directly, retaining 0, 1, or 2 bits.
    reserved={"cubic":0,"split":2,"ram":1,"unram":1}[kind]
    a,b,c=g
    for p in primes:
        roots=[r for r in range(p) if binary(g,r)%p==0]
        for r in roots: cols[p,r]=1<<(len(cols)+reserved)
        if len(roots)==3: add(sum(cols[p,r] for r in roots))
        if d%p==0:
            assert d%(p*p)!=0 and len(roots)==2
            simple,=[r for r in roots if (3*r*r+2*a*r+b)%p]
            add(cols[p,simple])
    ncols=len(cols)+reserved
    for k in range(1,radius+1):
        pairs=chain(((i,k) for i in range(-k,k+1)),
                    ((i,j) for i in (-k,k) for j in range(1,k)))
        for u,v in pairs:
            if gcd(u,v)!=1: continue
            n=abs(binary(g,u,v))
            e=v2(n)
            n>>=e
            relation=0
            if e and kind!="cubic":
                assert e<36
                vals=[v2((u-v*r)%(1<<36)) for r in roots2]
                if kind=="split":
                    x,y,z=vals
                    assert x+y+z==e
                    relation=(x^z)&1 | (((y^z)&1)<<1)
                elif kind=="ram":
                    x,=vals
                    assert x<=e
                    relation=(e-x)&1
                else:
                    x,=vals
                    assert x<=e and (e-x)%2==0
                    relation=(x+(e-x)//2)&1
            for p in primes:
                if n%p:continue
                mask=cols[p,u*pow(v,-1,p)%p]
                while n%p==0:
                    relation^=mask
                    n//=p
                if n==1:break
            if n==1:add(relation)
        if ncols-len(rows)<=target:break
    return B,ncols,len(rows),ncols-len(rows),k


def check(N,data):
    g,t,den,d=fields[N]
    A=data["A"]
    a,b,c,u,w=A
    b2=a*a+4*b
    b4=a*c+2*u
    b6=c*c+4*w
    disc=delta(*A)
    assert prod(factors(abs(disc)))==N and gcd(b2*b2-24*b4,N)==1
    f=(b2,8*b4,16*b6)
    assert any(all(binary(f,r)%p for r in range(p))
               for p in range(3,128) if spf[p]==p)
    substitute(f,g,[Fraction(i,den) for i in t])
    D=delta(0,g[0],0,g[1],g[2])//16
    assert D==d*isqrt(D//d)**2 and D//d==1<<v2(D//d)
    assert all(e==1 for p,e in factors(abs(D)).items() if p!=2)
    if N%2:assert b2%4==0 and b4%2==0 and b6%2==1
    else:assert b2%2
    kind,roots=at_two(g,d,disc,bool(N%2))
    # At a node at most one independent parity remains on the repeated roots.
    # A ramified quadratic contributes none since it has residue degree one.
    free=[p for p,k in factors(abs(disc)).items() if k%2==0 and (p!=2 or kind!="ram")]
    unit=1+int(d>0)
    cert=class_bound(g,d,kind,roots,4-unit-len(free))
    budget=cert[3]+unit+len(free)
    print(N,kind,free,cert,"upper",budget,flush=True)
    assert budget==4
    pts=data["points"]
    for x,y in pts:assert y*y+a*x*y+c*y==x**3+b*x*x+u*x+w
    P=[[4*x,1,4*(2*y+a*x+c),1] for x,y in pts]
    T=[0,f[0],0,f[1],f[2]]
    assert len(P)==4 and delta(*T)==4096*disc
    tests=check_points(T,P,delta(*T))
    assert tests==data["independence"]
    assert v2(data["degree"])>=budget+len(factors(N))-1


if __name__=="__main__":
    rows=json.loads((HERE/"rank4_certified.json").read_text())
    assert set(map(int,rows))==set(fields)
    for N in fields: check(N,rows[str(N)])
    print("PASS six Selmer upper bounds, 24 independent points and six base inequalities")
