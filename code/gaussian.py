"""A specialization of the two split-prime tests, including full rational 2-torsion."""
from fractions import Fraction as Q
from math import isqrt

def valuation(x,p):
    assert x
    def vp(a):
        n=0
        while a%p==0:
            a//=p
            n+=1
        return n
    return vp(x.numerator)-vp(x.denominator)

def parity(X,p):
    return tuple(valuation(X-F*a,p)%2 for a in roots)

def add(a,b):
    return tuple(i^j for i,j in zip(a,b,strict=True))

A,B=-7,6
roots=[1,2,-3]
def f(x): return x**3+A*x+B
assert all(f(a)==0 for a in roots)
u,v=16,1
t=Q(u,v)
q=u*u+v*v
ell=(127,103)
assert all(p>5 and all(p%k for k in range(2,isqrt(p)+1)) for p in (*ell,q))
assert q==257 and (q-1)%256==0
U=-B*(u**4+u*u*v*v+v**4)
W=A*u*u*q
x=Q(U,W)
F=f(x)
H=A*q*(U**3+A*U*W**2+B*W**3)
assert H==F*(W*W//u)**2
assert f(t*t*x)==t**6*F
assert valuation(F,q)==-3
assert all(valuation(F,p)==1 for p in ell)
points=[(F*x,F**2),(F*t*t*x,t**3*F**2)]
rows=[]
for X,Y in points:
    assert Y*Y==X**3+A*F**2*X+B*F**3
    a,b=[parity(X,p) for p in ell]
    rows.append(add(a,b))
    print('Kummer parities',a,b,'difference',rows[-1])
assert rows==[(1,1,0),(0,1,1)]
print('PASS: rank >= 2, primes',*ell,q,'squareclass representative',H)
