"""A second degree formula, using primitive zeta times symmetric square.
Run with GP executable, degree_sieve executable, and a group to evaluate.
"""
from fractions import Fraction
from functools import lru_cache
from math import isqrt
import re
from flint import arb_poly

from degree_sum import (argparse, sha256, json, time, arb, pi, zero, ORDER,
                        HERE, BASE, STEP, save, gp_eval, singleton, traces, moments,
                        bounds, kernel, tail, envelope, curve, delta, v2, check_points)


@lru_cache(maxsize=None)
def grid(u,v):
    X=4*pi*pi*u/v
    return arb_poly(kernel(X)),envelope(X/2)


def upward(k,d):
    """Dyadic upper endpoint for k/d, with relative gap at most 1/128."""
    shift=7+d.bit_length()-k.bit_length()
    if shift>=0:
        u=k<<shift
        h=1 if u>=128*d else 2
        return (h*u+d-1)//d,h<<shift
    raise ValueError("ratio too large for grid")


def cached(rows,d,limit):
    C=4*pi*pi/d
    main=err=unknown=zero
    count=0
    for i,j,missing,mass,vs in rows:
        u,v=upward(j,d)
        assert j*v<=u*d and 128*(u*d-j*v)<=u*d
        poly,major=grid(u,v)
        # Compose F's partial sum about the grid point with the affine map
        # 1-k*v/(u*d) = (1-j*v/(u*d)) + j*v/(u*d)*(1-k/j).
        beta=arb(j*v)/(u*d)
        if missing:
            unknown+=missing*major
        if mass:
            coeffs=poly(arb_poly([1-beta,beta])).coeffs()
            assert len(coeffs)==ORDER
            main+=sum(t*w for t,w in zip(vs,coeffs,strict=True))
            rho=arb(u*d-i*v)/(u*d)
            assert rho<arb(1)/32
            err+=mass*(2*rho)**ORDER*major
        count+=1
        if j>=limit*d:break
    assert j>=limit*d
    return [v*C for v in (main,err,unknown,tail(j,d))],count


def cases(group):
    if group=="equality":
        for label,A,r,*_ in json.loads((HERE/"cubics.json").read_text()):
            yield label,int(re.match(r"\d+",label).group()),A,r
    if group=="squares":
        for p,h,A,lo,hi,*_ in json.loads((HERE/"squares.json").read_text()):
            if lo>=2:
                assert h==2 and lo==hi
                yield str(p),p*p,A,lo
    if group=="rank4":
        for n in sorted(map(int,json.loads((HERE/"rank4.json").read_text()))):
            yield str(n),n,curve(n),4
    if group=="test":
        yield "43",1849,[1,0,1,-39,-27],1
        yield "916c1",916,[0,0,0,-4,1],2
        yield "106276b1",106276,[0,-1,0,-54,169],3
        yield "1259",1259**2,[1,-1,1,-79,-256],2


def locals_at_bad_primes(N,A):
    n=N
    Q=P=R=scalar=1
    D=abs(delta(*A))
    for p in range(2,isqrt(N)+2):
        if n%p:continue
        n//=p
        Q*=p
        if n%p:continue
        n//=p
        assert n%p and (p==2 or p>=5)
        v=0
        while D%p==0:
            v+=1;D//=p
        if p==2:
            assert v==4
        else:
            assert v in (2,4)
        # Inertia has order 3 or 6. Frobenius commutes iff p = 1 mod 3.
        if p%3==1:
            P*=p
            scalar*=p-1
        else:
            R*=p
            scalar*=p+1
    Q*=n
    assert Q*P*R==N
    return Q,P,R,scalar


def check_model(gp,N,A,r,descend):
    code='print([ellglobalred(E)[1],ellminimalmodel(E)[1..5]])'
    if descend:
        code+='\nZ=ellrank(E);print([Z[1],Z[2],Z[3],apply(x->[numerator(x[1]),denominator(x[1]),numerator(x[2]),denominator(x[2])],Z[4])])'
    s=gp_eval(gp,A,code).splitlines()
    assert json.loads(s[0])==[N,A]
    out=dict(isogeny=singleton(A))
    if descend:
        lo,hi,ct,points=json.loads(s[1])
        assert r==lo==hi==len(points)
        a,b,c,d,e=A
        T=[0,a*a+4*b,0,8*(a*c+2*d),16*(c*c+4*e)]
        pts=[]
        for u,v,w,h in points:
            x,y=Fraction(u,v),Fraction(w,h)
            X,Y=4*x,4*(2*y+a*x+c)
            pts.append([X.numerator,X.denominator,Y.numerator,Y.denominator])
        out.update(points=points,ct=ct,independence=check_points(T,pts,delta(*T)))
    return out


def solve(gp,sieve,case,group):
    key,N,A,r=case
    Q,P,R,scalar=locals_at_bad_primes(N,A)
    info=check_model(gp,N,A,r,group=="squares")
    start=time.time()
    if group=="rank4":
        limit=16
        cut=json.loads((HERE/"rank4_certified.json").read_text())[key]["cut"]
    elif P*R>2:
        limit=24
        cut=8*Q
    else:
        limit=18
        cut=3*Q
    for B in [cut,min(limit*Q,cut+Q),limit*Q]:
        raw=traces(gp,A,N,B,start)
        rows=moments(sieve,Q,limit*Q,B,raw,primitive=(P,R))
        rec,box=bounds([Q],rows,A,limit,scalar,cached)
        degree=box.unique_fmpz()
        if degree is not None:
            m=int(degree)
            assert m>0 and m-1<box and box<m+1
            progress_row=dict(N=N,A=A,rank=r,degree=m,valuation=v2(m),cut=B,
                  stop=limit*Q,primes=raw.count(b"\n"),traces=sha256(raw).hexdigest(),
                  Q=Q,P=P,R=R,scalar=scalar,**info,**rec)
            return progress_row
        print("wider trace table needed",N,B,box,flush=True)
    raise ArithmeticError(key)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("gp")
    ap.add_argument("sieve")
    ap.add_argument("group",choices=["test","squares","equality","rank4"])
    ap.add_argument("--replay",action="store_true")
    params=ap.parse_args()
    BASE.mkdir(exist_ok=True,parents=True)
    name=params.group
    sample=list(cases(name))
    file=(BASE if name=="test" else HERE)/("tame_"+name+".json")
    data=json.loads(file.read_text()) if file.exists() else {}
    start=time.time()
    for i,case in enumerate(sample,1):
        key=case[0]
        if key in data and not params.replay:continue
        result=solve(params.gp,params.sieve,case,name)
        if key in data:assert result==data[key]
        data[key]=result
        save(file,data)
        status=dict(status="done" if i==len(sample) else "running",stage=name,
                    started=start,updated=time.time(),done=i,total=len(sample),
                    label=key,m=result["degree"],v=result["valuation"])
        save(BASE/f"tame-{name}-status.json",status)
        save(BASE/f"{case[1]}-status.json",dict(status,status="done",done=1,total=1))
        with (BASE/f"tame-{name}.jsonl").open("a") as log:
            print(json.dumps(status),file=log)
        print(i,len(sample),key,result["interval"],result["degree"],result["valuation"],
              round(time.time()-start,2),flush=True)
    assert set(data)=={case[0] for case in sample}
    print(name,len(data),"certificates",grid.cache_info())


if __name__=="__main__":
    main()
