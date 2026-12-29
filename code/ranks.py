"""Check the 167 ranks over Q with rational points and exact cubic field relations.
No computer algebra libraries, large tables, BSD, or external data needed for verification.
"""
import json,sys
from fractions import Fraction
from cubic import bound
from sources import HERE,CACHE
from sample import spf,v2,delta

def check_points(A, coords, disc):
    a1,a2,a3,a4,a6=A
    assert a1==a3==0
    def f(x): return x**3+a2*x**2+a4*x+a6
    pts=[(Fraction(a,b),Fraction(c,d)) for a,b,c,d in coords]
    assert all(y*y==f(x) for x,y in pts)
    tests={}
    for p in range(3,2000,2):
        if spf[p]!=p or disc%p==0: continue
        if any(x.denominator%p==0 for x,y in pts): continue
        for root in range(p):
            if f(root)%p: continue
            res=[(x.numerator*pow(x.denominator,-1,p)-root)%p for x,y in pts]
            if 0 in res: continue
            mask=sum(1<<i for i,t in enumerate(res) if pow(t,(p-1)//2,p)==p-1)
            reduced=mask
            while reduced:
                bit=reduced.bit_length()-1
                if bit not in tests:
                    tests[bit]=(reduced,p,root,mask)
                    break
                reduced^=tests[bit][0]
            if len(tests)==len(pts):
                return [list(t[1:]) for t in tests.values()]
    raise ValueError((A,pts,'no independence certificate'))

def main():
    rows=json.loads((HERE/'cubics.json').read_text())
    source=HERE/'points.json'
    if sys.argv[1:]==['--collect']:
        pts=[json.loads(l) for l in (CACHE/'points.tmp').read_text(encoding='utf-8-sig').splitlines()]
        assert len(pts)==167 and [x[0] for x in pts]==[x[0] for x in rows]
        source.write_text('[\n'+',\n'.join(json.dumps(x) for x in pts)+'\n]\n',newline='\n')
    pts=json.loads(source.read_text())
    assert len(set(row[0] for row in rows))==len(rows)==len(pts)==167
    primes=[]
    for z,(name,local,coords) in zip(rows,pts,strict=True):
        label,A,r,m,disc,B,C,cols,rel,rho,k,upper=z
        assert name==label and delta(*A)==disc and len(coords)==r==upper==v2(m)
        assert C>=B and bound(A,disc,rho,C-B,k)==(B,C,cols,rel,rho,k)
        assert local[0]==4*abs(disc//16) and local[2]==4 and local[3] in (1,2)
        cyclic=abs(disc)==16*163**2
        assert upper==rho+1+(disc>0)-cyclic
        if cyclic:
            assert A==[0,-1,0,-54,169]
            assert 3**3-3**2-54*3+169==5**2 and (disc//16)%5!=0
            assert 4**3-4**2-54*4+169>0 and 5**3-5**2-54*5+169<0
        tests=check_points(A,coords,disc)
        primes.extend(t[0] for t in tests)
        assert local[8:]==[r]*5 and local[6]==local[7]==(disc>0)
        # A nonidentity real component has x to the left of the larger
        # stationary point of f. Check this without floating-point roots.
        if disc>0:
            b,c=A[1],A[3]
            assert any(3*x+b<0 or (3*x+b)**2 < b*b-3*c
                       for x in (Fraction(a,q) for a,q,_,_ in coords))
    print(f'PASS: {len(rows)} exact ranks, {len(primes)} independent points. Largest test prime {max(primes)}.')

if __name__=='__main__':
    main()
