"""The -163 companion. Exact checks of both local lines and L(E,1).
All computations use integers or rational numbers. No GP or curve database.
"""
from fractions import Fraction as Fr
from math import factorial
from sample import delta, spf
from cubic import substitute


def f(x):
    return x**3-x*x-54*x+169


def mul(u,v,m):
    c=[0]*5
    for i,a in enumerate(u):
        for j,b in enumerate(v):
            c[i+j]+=a*b
    for i in (4,3):
        c[i-1]+=c[i]
        c[i-2]+=54*c[i]
        c[i-3]-=169*c[i]
    return tuple(a%m for a in c[:3])


def seventh(u):
    z=(1,0,0)
    for i in range(7):z=mul(z,u,4)
    return z


def lines():
    g=(-1,-54,169)
    assert delta(0,-1,0,-54,169)==16*163**2
    assert f(0)%2==f(1)%2==1
    sigma=(38,-4,-1)
    substitute(g,g,sigma)
    assert f(-9)<0<f(-8) and f(4)>0>f(5) and f(6)>0
    assert 38-4*5-5*5<0
    assert f(3)==25
    L=(1,2,2)
    T=(3,2,0)
    assert seventh((3,-1,0))==L
    assert seventh(tuple(3-x if i==0 else -x for i,x in enumerate(sigma)))==T
    for d,x in [(1,3),(5,7),(3,1),(7,5)]:
        assert (d*f(x))%8==1
        assert seventh((d*x,-d,0))==(L if d%4==1 else T)
    for e in (1,3,5,7):
        k=e+2
        assert e*(k**3-2*k*k-216*k+1352)%8==1
        assert seventh((e*k,-2*e,0))==T
    print("PASS both local lines and all eight dyadic squareclasses")


def coeffs(M):
    a=[0,1]
    for n in range(2,M+1):
        p=spf[n]
        if p==2 or p==163:a.append(0)
        elif p==n:
            squares={i*i%p for i in range(1,p)}
            residues=[(-163*f(i))%p for i in range(p)]
            a.append(-sum(0 if r==0 else 1 if r in squares else -1 for r in residues))
        elif n%(p*p)==0:a.append(a[p]*a[n//p]-p*a[n//p//p])
        else:a.append(a[p]*a[n//p])
    return a


def central():
    M=1536
    a=coeffs(M)
    assert all(a[p]**2<=4*p for p in range(2,M+1) if spf[p]==p)
    def at(k,j):
        return sum(Fr((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(j+1))
    def expminus(x,j):
        return sum((-x)**i/factorial(i) for i in range(j+1))
    # Machin's formula, followed by alternating bounds for the exponential.
    pi_lo=16*at(5,19)-4*at(239,6)
    pi_hi=16*at(5,20)-4*at(239,7)
    assert 3<pi_lo<pi_hi<4
    S=10**30
    lo=int(S*expminus(pi_hi/163,15))
    hi=int(S*expminus(pi_lo/163,16))+1
    assert 0<lo<=hi<S
    l=h=S
    lower=upper=cl=ch=0
    for n in range(1,M+1):
        l=l*lo//S
        h=-(-h*hi//S)
        m,z=sorted([l*a[n],h*a[n]])
        lower+=m
        upper+=z
        cl+=2*m//n
        ch+=-(-2*z//n)
    t=Fr(hi,S)
    # |a_n| <= 2n. q^M <= h/S.
    err_f=2*Fr(h,S)*t*((M+1)-M*t)/(1-t)**2
    err_c=4*Fr(h,S)*t/(1-t)
    for tag,m,z,err in [('Fricke fixed point',lower,upper,err_f),('L(1)',cl,ch,err_c)]:
        low,high=Fr(m,S)-err,Fr(z,S)+err
        assert high<0 or low>0
        scale=10**6
        print(tag,low*scale//1,-(-high*scale//1),"in millionths")


if __name__=="__main__":
    lines()
    central()
