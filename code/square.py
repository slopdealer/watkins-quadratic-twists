"""Generate prime-square levels from integral invariants. No curve database required."""
from math import isqrt
from sympy import isprime
import sys


def models(c4, c6):
    for a1 in (0, 1):
        for a2 in (-1, 0, 1):
            b2 = a1 + 4*a2
            b4, r = divmod(b2**2-c4, 24)
            if r: continue
            b6, r = divmod(-b2**3+36*b2*b4-c6, 216)
            if r: continue
            a3 = b6 % 4
            if a3 <= 1 and (b4-a1*a3) % 2 == 0:
                yield [a1, a2, a3, (b4-a1*a3)//2, (b6-a3)//4]


def candidates(limit, xmax=100, ymax=70):
    # k=2,4: p^e x^3 - y^2 = +/- 1728, e=k/2. Restrict |y| by a search box.
    for s in (-1728, 1728):
        for x in range(-12, xmax+1):
            if not x: continue
            cube = x**3
            for y in range(0, min(120000, isqrt(max(0, limit*limit*cube-s)))+1):
                q, r = divmod(y*y+s, cube)
                if r or q < 5: continue
                if q <= limit and isprime(q):
                    yield q, 2, q*x, q*y
                p = isqrt(q)
                if p*p == q and p <= limit and isprime(p):
                    yield p, 4, q*x, q*y
        # k=3: x^3 - p y^2 = +/- 1728.
        for y in range(1, ymax+1):
            for x in range(-12, int((limit*y*y+1728)**(1/3))+2):
                p, r = divmod(x**3-s, y*y)
                if not r and 5 <= p <= limit and isprime(p):
                    yield p, 3, p*x, p*p*y


def search(lo, hi):
    found = set()
    for p, k, u, v in candidates(hi):
        if p < lo: continue
        # Include the complementary locally minimal twist (k+6).
        for a, b, j in [(u,v,k), (u*p**2, v*p**3,k+6)]:
            assert abs(a**3-b**2) == 1728*p**j
            for sign in (1,-1):
                for A in models(a, sign*b):
                    found.add((p,j,tuple(A)))
    return [[p,k,list(A)] for p,k,A in sorted(found)]


if __name__ == '__main__':
    print('V='+str(search(*map(int, sys.argv[1:3])))+';')
