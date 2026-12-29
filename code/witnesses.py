"""Exact checks on the three twist examples. See PROOFS.md for the rank bounds."""
from fractions import Fraction as Q
from ranks import check_points
from sample import delta,v2,spf
from math import prod

def data(A,p):
    assert p>=3 and spf[p]==p and delta(*A)%p
    a,b,c,d,e=A
    vals=[((a*x+c)**2+4*(x**3+b*x*x+d*x+e))%p for x in range(p)]
    trace=-sum(0 if not x else 1 if pow(x,(p-1)//2,p)==1 else -1 for x in vals)
    return trace,{0:0,1:1,3:2}[vals.count(0)]

def check(A,m,N,primes,D,B,points,expected):
    assert D%4==1 and abs(D)==prod(primes) and len(primes)==len(set(primes))
    assert delta(*B)==delta(*A)*D**6*(4096 if N==433 else 1)
    tests=check_points(B,points,delta(*B))
    answers=[]
    for p in primes:
        ap,t=data(A,p)
        m*=(p-1)*((p+1)**2-ap*ap)
        answers.append((ap,t))
    assert (answers,m)==expected
    print('N, normalized degree, v2, independent rows (prime,root,mask):',N*D*D,m,v2(m),tests)

assert check_points([0,1,0,0,64],[[-4,1,4,1],[0,1,8,1]],-433*4096)
D=-131
points=[(297,4736),(353,6276)]
assert all(y*y+x*y+y==x**3-358*x-2250723 for x,y in points)
check([1,0,0,0,1],28,433,[131],D,[0,D,0,0,64*D**3],
      [[4*x+44,1,4*(2*y+x+1),1] for x,y in points],([(-3,0)],63390600))

D=-79
check([0,1,0,3,4],108,1324,[79],D,[0,-1,0,16643,-1521186],
      [[687,1,18267,1],[3558,49,87366,343]],([(-1,0)],53905176))

D=-81695
check([0,0,0,-4,1],132,916,[5,16339],D,[0,0,0,-4*D**2,D**3],
      [[-343119,4,266962921,8],[-343119,16,266962921,64],
       [26925977811,130321,2471150303371516,47045881]],
      ([(-3,0),(4,2)],62187150425444352))

t=2
x=Q(t**4+t**2+1,4*t*t*(t*t+1))
a=x**3-4*x+1
assert (t*t*x)**3-4*t*t*x+1==a*t**6 and a==Q(-16339,512000)
assert a==D*Q(1,1600)**2
for root,expected in [(5,[-1,-1]),(19,[1,-1])]:
    assert (root**3-4*root+1)%53==0
    assert [pow(u.numerator*pow(u.denominator,-1,53),26,53) for u in
            (a*(x-root),a*(t*t*x-root))]==[e%53 for e in expected]
print('PASS: rank-two progression t = 2 mod 53')
