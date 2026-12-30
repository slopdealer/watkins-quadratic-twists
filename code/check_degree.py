"""Independent integer and Bessel checks for both degree calculations.
No published degree is supplied to the coefficient engine.
"""
from degree_sum import (argparse, json, time, isqrt, arb, pi, zero, subprocess, sha256,
                        HERE, BASE, traces, curve, gp_eval, moments, bounds,
                        divisors, save, spf, v2)
from tame_degree import cached, locals_at_bad_primes, cases


def direct_ellan(gp,A,M):
    return [0]+json.loads(gp_eval(gp,A,f"print(ellan(E,{M}))"))


def weights(x,Q,primitive):
    """Use the square-divisor convolution and then a separate Euler adjustment."""
    M=len(x)-1
    b=[0]*(M+1)
    for l in range(1,isqrt(M)+1):
        for n in range(1,M//(l*l)+1):
            b[n*l*l]+=(l*x[n])**2
    if primitive is not None:
        P,R=primitive
        for p in range(2,min(Q,M)+1):
            if Q%p or spf[p]!=p or R%p==0:continue
            if P%p!=0:
                for k in reversed(range(p,M+1,p)):
                    b[k]+=p*b[k//p]
            else:
                was=list(b)
                step=p
                while step<=M:
                    for k in range(step,M+1,step):
                        b[k]+=2*step*was[k//step]
                    step*=p
    return b


def check_integer(gp,sieve,N,A,Q,M,B,primitive):
    t=time.time()
    x=direct_ellan(gp,A,M)
    b=weights(x,Q,primitive)
    missed=[0]*(M+1)
    for p in range(B+1,M+1):
        if spf[p]==p:
            assert Q%p!=0
            for k in range(p,M+1,p):
                missed[k]=4*p*b[k//p]
                assert 0<=b[k]<=missed[k]
                b[k]=0
    raw=traces(gp,A,N,B,t)
    args=[sieve,str(B),str(M),str(Q),"64"]
    if primitive:args+=list(map(str,primitive))
    out=subprocess.run(args,input=raw,capture_output=True,check=True).stdout
    blocks=moments(sieve,Q,M,B,raw,primitive=primitive)
    seen=0
    for line,(first,last,miss,mass,ivs) in zip(out.splitlines(),blocks,strict=True):
        i,j,unknown,bits,W,*s=map(int,line.split())
        assert (first,last,miss)==(i,j,unknown)
        assert unknown==sum(missed[i:j+1]) and mass==sum(b[i:j+1])
        power=[1]*(j-i+1)
        for a,(u,v) in enumerate(zip(s,ivs,strict=True)):
            actual=sum(c*w for c,w in zip(b[i:j+1],power,strict=True))
            rem=(actual<<bits)-u*W**a
            assert 0<=rem<=a*(j-i+1)*W**a
            assert (v*j**a).contains(arb(actual))
            power=[t*(j-i-k) for k,t in enumerate(power)]
            seen+=1
    return dict(N=N,mode="primitive" if primitive else "cusps",length=M,cut=B,
                blocks=len(blocks),moments=seen,omitted=sum(v>0 for v in missed))


def direct_kernel(gp,sieve,N,A,limit,primitive):
    Q,P,R,scalar=locals_at_bad_primes(N,A)
    if primitive:
        dirs=[Q]
        pr=(P,R)
    else:
        assert N==Q
        dirs=divisors(N)
        pr=None
    M=Q*limit
    b=weights(direct_ellan(gp,A,M),Q,pr)
    raw=traces(gp,A,N,M,time.time())
    rows=moments(sieve,Q,M,M,raw,primitive=pr)
    vals,box=bounds(dirs,rows,A,limit,scalar,cached)
    vals2,box2=bounds(dirs,rows,A,limit,scalar)
    from degree_sum import area
    total=zero
    for d in dirs:
        stop=next(j for i,j,*_ in rows if j>=d*limit)
        for k in range(1,stop+1):
            if not b[k]:continue
            z=4*pi*(arb(k)/d).sqrt()
            total+=arb(b[k])/k*z*(z*z.bessel_k(0)-z.bessel_k(1))
    direct=total*2*pi*scalar/area(A)
    for v in (vals,vals2):
        m=arb(v["main"])
        e=arb(v["taylor"])
        assert (m+arb(0,e.upper())).overlaps(direct)
    for t in (box,box2):
        assert t.contains(direct)
    return dict(N=N,direct=str(direct),grid=str(box),regular=str(box2))


def check_batch(gp):
    rank4=json.loads((HERE/"rank4_certified.json").read_text())
    result={}
    for name in ("squares","equality","rank4"):
        f=HERE/f"tame_{name}.json"
        if not f.exists():continue
        data=json.loads(f.read_text())
        sample=list(cases(name))
        if len(data)!=len(sample):continue
        if name=="squares":
            previous={str(p):deg for p,h,A,r,hi,c,deg,*_ in json.loads((HERE/"squares.json").read_text()) if r>=2}
        elif name=="equality":
            previous={k:m for k,A,r,m,*_ in json.loads((HERE/"cubics.json").read_text())}
        else:
            previous={k:v["degree"] for k,v in rank4.items()}
        assert set(data)==set(previous)
        for key,N,A,r in sample:
            v=data[key]
            assert (N,A,r)==(v["N"],v["A"],v["rank"])
            assert v["degree"]==previous[key] and v["valuation"]==v2(v["degree"])
            assert v["degree"]-1<arb(v["lower"]) and arb(v["upper"])<v["degree"]+1
            assert arb(v["lower"])<v["degree"] and v["degree"]<arb(v["upper"])
            if name=="equality":assert v["valuation"]==r
            if name=="rank4":
                # Formula (2) may request more traces because of its coarser
                # omitted-prime majorant. Check both recorded digests and every
                # byte of the common prefix independently of the degree match.
                base=rank4[key]
                assert v["cut"]>=base["cut"]
                small=traces(gp,A,N,base["cut"],time.time(),report=False)
                large=traces(gp,A,N,v["cut"],time.time(),report=False)
                assert sha256(small).hexdigest()==base["traces"]
                assert sha256(large).hexdigest()==v["traces"]
                assert small.count(b"\n")==base["prime_count"]
                assert large.count(b"\n")==v["primes"] and large.startswith(small)
        result[name]=dict(count=len(data),primes=sum(v["primes"] for v in data.values()),
            min_gap=min(v["valuation"]-v["rank"] for v in data.values()),
            max_gap=max(v["valuation"]-v["rank"] for v in data.values()))
    return result


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("gp")
    ap.add_argument("sieve")
    ap.add_argument("--batch",action="store_true")
    par=ap.parse_args()
    gp,sieve=par.gp,par.sieve
    BASE.mkdir(exist_ok=True,parents=True)
    f=HERE/"check_degree.json"
    if par.batch:rec=json.loads(f.read_text())
    else:
        rec=dict(integer=[],kernel=[])
        for N,A,M,B,prim in [(11,curve(11),65537,1009,False),
                              (614066,curve(614066),49149,1009,False),
                              (106276,[0,-1,0,-54,169],65537,1009,True),
                              (916,[0,0,0,-4,1],50011,997,True),
                              (1259**2,[1,-1,1,-79,-256],50011,1259,True),
                              (43**2,[1,0,1,-39,-27],40009,40009,True)]:
            Q,P,R,_=locals_at_bad_primes(N,A)
            rec["integer"].append(check_integer(gp,sieve,N,A,Q,M,B,(P,R) if prim else None))
            print(rec["integer"][-1],flush=True)
        for N,A,m,pr in [(11,curve(11),16,False),(43**2,[1,0,1,-39,-27],6,True)]:
            rec["kernel"].append(direct_kernel(gp,sieve,N,A,m,pr))
            print(rec["kernel"][-1],flush=True)
    rec["batch"]=check_batch(gp)
    print(rec["batch"])
    if par.batch:assert set(rec["batch"])=={"squares","equality","rank4"}
    save(f,rec)


if __name__=="__main__":
    main()
