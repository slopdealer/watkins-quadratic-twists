"""Enclose the Petersson norm from the Fourier coefficients and cusp widths.
The squarefree driver specializes the Nelson-Collins expansion to weight two.
Uses python-flint and PARI/GP. No numerical modular degree is used as input.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import argparse
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import subprocess
import time

from flint import arb, acb_poly, ctx

from sources import HERE, CACHE
from sample import delta, v2, spf
from ranks import check_points
BASE = CACHE / "certified_degree"
STEP = 1 << 18
ctx.prec = 192
pi = arb.pi()
zero = arb(0)


def save(path,data):
    tmp = path.with_suffix('.part')
    tmp.write_text(json.dumps(data,sort_keys=True,indent=2)+'\n',encoding='utf-8',newline='\n')
    for attempt in range(8):
        try:
            os.replace(tmp,path)
            return
        except PermissionError:
            # A Windows reader may still hold the previous status file open.
            if attempt == 7:
                raise
            time.sleep(0.05 * (attempt+1))


def progress(stage, N, start, done, total, **fields):
    row = dict(stage=stage, N=N, started=start, updated=time.time(),
               status="done" if stage=="complete" else "running", done=done,
               total=total, **fields)
    save(BASE/f"{N}-status.json",row)
    print(stage,N,done,total,round(row["updated"]-start,2),fields,flush=True)
    with (BASE/f"{N}-progress.jsonl").open("a") as file:
        print(json.dumps(row),file=file)


def gp_eval(gp, A, code):
    pre = "default(nbthreads,1)\n"+f"E=ellinit({A});\n"
    r = subprocess.run([gp,"-q","-f"], input=pre+code+"\nquit\n",text=True,
                       capture_output=True,check=True)
    if r.stderr.strip():
        raise ArithmeticError(r.stderr[:500])
    return r.stdout


def traces(gp, A, N, B, start, report=True):
    files = []
    for j in range(0,B,STEP):
        end = min(j+STEP,B)
        key = sha256(json.dumps([A,j,end]).encode()).hexdigest()[:20]
        path = BASE/(key+".txt")
        if not path.exists():
            code = f'print(primepi({end})-primepi({j}))\nforprime(q={j+1},{end},print(q," ",ellap(E,q)))'
            s = gp_eval(gp,A,code)
            count, body = s.split("\n",1)
            assert int(count) == body.count("\n")
            tmp = path.with_suffix(".tmp")
            tmp.write_text(body,encoding="ascii",newline="\n")
            os.replace(tmp,path)
        files.append(path)
        if report:
            progress("traces",N,start,end,B)
    return b"".join(p.read_bytes() for p in files)


def curve(N):
    if N == 11:
        return [0,-1,1,-10,-20]
    return json.loads((HERE/"rank4.json").read_text())[str(N)][0]


def area(A):
    a,b,c,d,e = A
    b2,b4,b6 = a*a+4*b,a*c+2*d,c*c+4*e
    roots = acb_poly([b6,2*b4,b2,4]).roots(tol=1e-32)
    # Each ball meeting the real line is stable under conjugation
    # after enlargement by reflection. Separate from every other ball.
    for i,x in enumerate(roots):
        for j,y in enumerate(roots):
            if i != j and 0 in x.imag:
                assert not x.conjugate().overlaps(y)
    reals = sorted(w.real for w in roots if 0 in w.imag)
    if len(reals)==3:
        L,scale = reals,1
    else:
        assert len(reals)==1
        x = reals[0]
        u = 3*x+arb(b2)/4
        v = 3*x*x+arb(b2)/2*x+arb(b4)/2
        assert v>0
        L,scale = [u-2*v.sqrt(),zero,u+2*v.sqrt()],2
    assert L[0] < L[1] < L[2]
    t = (L[2]-L[0]).sqrt()
    return scale*pi*pi/(t.agm((L[2]-L[1]).sqrt())*t.agm((L[1]-L[0]).sqrt()))

ORDER = 12


def moments(sieve,N,M,B,raw,divisor=64,primitive=None):
    args=[sieve,str(B),str(M),str(N),str(divisor)]
    if primitive is not None:args+=list(map(str,primitive))
    data=subprocess.run(args,input=raw,capture_output=True,check=True).stdout
    rows=[]
    want=1
    for line in data.splitlines():
        first,last,missing,bits,W,*s=map(int,line.split())
        count=last-first+1
        assert first==want and first<=last<=M and len(s)==ORDER
        assert W==1<<(count-1).bit_length() and 0<=bits<=34
        assert 64*(count-1)<=last and missing>=0
        assert all(0<=v<=s[0] for v in s)
        mass=s[0]>>bits
        assert mass<<bits==s[0]
        # Each normalized moment was rounded down at most i times per term.
        # The kth term is multiplied by (last-k)/W at each iteration.
        scale=arb(W)/last
        units=arb(1)/(1<<bits)
        vals=[arb(mass)]
        power=arb(1)
        for i in range(1,ORDER):
            power*=scale
            delta=i*count if mass and count>1 else 0
            vals.append(arb(s[i],delta)*units*power)
        rows.append((first,last,missing,mass,vals))
        want=last+1
    assert want==M+1
    return rows


def envelope(x):
    z=2*x.sqrt()
    return 4*z.bessel_k(0)+4*z.bessel_k(1)/z


def kernel(x):
    z=2*x.sqrt()
    h=[2*z.bessel_k(0),z*z.bessel_k(1)]
    for j in range(1,ORDER):
        h.append((x*h[j-1]+j*j*h[j])/(j*(j+1)))
    return [2*h[i]-(i+1)*h[i+1]/x for i in range(ORDER)]


def tail(last,d):
    # 8 k^2 envelope for B(k), 4 exp(-z) for the Bessel kernel.
    assert last>=d
    z=4*pi*(arb(last)/d).sqrt()
    poly=arb(1)
    for j in range(1,6):
        poly=z**j+j*poly
    return 64*(arb(d)/(4*pi)**2)**3*(-z).exp()*poly


def evaluate(rows,d,limit):
    C=4*pi*pi/d
    main=err=unknown=zero
    count=0
    for i,j,missing,mass,vs in rows:
        if missing:
            unknown+=missing*envelope(C*i)
        if mass:
            x=C*j
            main+=sum(v*w for v,w in zip(vs,kernel(x),strict=True))
            if j>i:
                err+=mass*(arb(2*(j-i))/j)**ORDER*envelope(x/2)
        count+=1
        if j>=limit*d:
            break
    assert j>=limit*d
    return [v*C for v in (main,err,unknown,tail(j,d))],count


def divisors(n):
    d=[1]
    for p in range(2,isqrt(n)+1):
        if n%p:continue
        n//=p
        assert n%p
        d+=[a*p for a in d]
    if n>1:d+=[a*n for a in d]
    return sorted(d)


def bounds(dirs,rows,A,limit,scalar=1,evaluator=evaluate):
    volume=area(A)
    parts=[zero]*4
    totals=0
    for d in dirs:
        summands,blocks=evaluator(rows,d,limit)
        parts=[a+b for a,b in zip(parts,summands,strict=True)]
        totals+=blocks
    main,taylor,missing,omitted=[p*2*pi*scalar/volume for p in parts]
    eps=taylor+missing+omitted
    assert eps>0
    box=main+arb(0,eps.upper())
    return dict(volume=str(volume),main=str(main),taylor=str(taylor),missing=str(missing),
                tail=str(omitted),blocks=totals,interval=str(box),lower=str((main-eps).lower()),
                upper=str((main+eps).upper())),box

def singleton(A):
    """Exclude all rational prime isogenies by good Frobenius tests."""
    todo={2,3,5,7,11,13,17,19,37,43,67,163}
    a,b,c,d,e=A
    disc=delta(*A)
    evidence=[]
    for p in range(2,200):
        if p!=spf[p] or disc%p==0:continue
        ap=p-sum((y*y+a*x*y+c*y-x**3-b*x*x-d*x-e)%p==0
                 for x in range(p) for y in range(p))
        rem={q for q in todo if q!=p and
             (ap%2 if q==2 else pow(ap*ap-4*p,(q-1)//2,q)==q-1)}
        if rem:evidence.append([p,ap,sorted(rem)])
        todo-=rem
        if not todo:return evidence
    raise ArithmeticError(("isogeny unresolved",A,sorted(todo)))


def rank(gp,A,N):
    code='R=ellrank(E);print([ellglobalred(E)[1],ellminimalmodel(E)[1..5],R[1],R[2],R[3],R[4]])'
    n,model,lo,hi,ct,pts=json.loads(gp_eval(gp,A,code))
    assert n==N and model==A and lo==hi==len(pts)
    a,b,c,d,e=A
    T=[0,a*a+4*b,0,8*(a*c+2*d),16*(c*c+4*e)]
    assert delta(*T)==4096*delta(*A)
    tests=check_points(T,[[4*x,1,4*(2*y+a*x+c),1] for x,y in pts],delta(*T))
    return dict(rank=hi,ct=ct,points=pts,independence=tests)


def certify(gp,sieve,N,B,limit=14):
    start=time.time()
    A=curve(N)
    dirs=divisors(N)
    iso=singleton(A)
    descent=rank(gp,A,N)
    assert descent["rank"]==4 and descent["ct"]==0
    M=limit*N
    raw=traces(gp,A,N,B,start)
    rows=moments(sieve,N,M,B,raw)
    progress("moments",N,start,len(rows),len(rows))
    rec,box=bounds(dirs,rows,A,limit)
    value=box.unique_fmpz()
    info=dict(N=N,A=A,isogeny=iso,**descent,**rec,cut=B,stop=M,
              traces=sha256(raw).hexdigest(),prime_count=raw.count(b"\n"))
    if value is None:
        progress("increase prime bound",N,start,B,M,interval=str(box))
        return None
    m=int(value)
    assert m>0 and m-1<box and box<m+1
    info.update(degree=m,valuation=v2(m))
    save(BASE/f"rank4-{N}.json",info)
    progress("complete",N,start,1,1,interval=str(box),m=m,v2=v2(m))
    return info


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("gp")
    ap.add_argument("sieve")
    ap.add_argument("levels",nargs="*",type=int)
    ap.add_argument("--replay",action="store_true")
    args=ap.parse_args()
    BASE.mkdir(exist_ok=True,parents=True)
    data=json.loads((HERE/"rank4.json").read_text())
    f=HERE/"rank4_certified.json"
    results=json.loads(f.read_text()) if f.exists() else {}
    for n in (args.levels or sorted(map(int,data))):
        if str(n) in results and not args.replay:continue
        for blocks in range(5,16):
            result=certify(args.gp,args.sieve,n,blocks*STEP)
            if result:break
        if not result:raise ArithmeticError(n)
        if str(n) in results:assert result==results[str(n)]
        results[str(n)]=result
        save(f,results)


if __name__=="__main__":
    main()
