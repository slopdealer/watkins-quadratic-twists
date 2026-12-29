import gzip
"""Recount and strengthen the old finite certificate. No changes to the original run."""
from collections import Counter
from csv import reader
from hashlib import sha256
import json
from sources import OLD, HERE, CACHE, inputs

def v2(m):
    assert m > 0
    return (m & -m).bit_length()-1

def delta(a,b,c,d,e):
    b2=a*a+4*b
    b4=a*c+2*d
    b6=c*c+4*e
    b8=(b2*b6-b4*b4)//4
    return -b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6

spf = list(range(500001))
for p in range(2,708):
    if spf[p] == p:
        for i in range(p*p,500001,p):
            if spf[i] == i:
                spf[i] = p

def factors(n):
    f = {}
    while n > 1:
        p = spf[n]
        f[p] = f.get(p,0)+1
        n //= p
    return f

def check():
    CACHE.mkdir(parents=True,exist_ok=True)
    file = OLD/'certificate.csv.gz'
    digest = sha256(gzip.decompress(file.read_bytes())).hexdigest()
    assert digest == '7cbf0c83ee784661ca008f9046de3240abd65afa51f01c8dbb9948ff7df584e0'
    groups, sharp, minima = {}, Counter(), {}
    equality, classes, seen, rows = [], set(), set(), Counter()
    power, sample = [], {}
    arity = Counter()
    with gzip.open(file,'rt',encoding='ascii',newline='') as stream:
        it = reader(stream)
        next(it)
        for label,n,b,k,r,t,m,v,s in it:
            n,r,t,m,v,s = map(int,(n,r,t,m,v,s))
            assert 4<=n<500000 and spf[n]!=n and r>=2 and v2(m)==v and s==v-r
            assert label == str(n)+b+k and label not in seen
            seen.add(label)
            f = factors(n)
            a, w = f.get(2,0),len(f)
            shape = 'other'
            if w==2 and a==2:
                j = next(e for p,e in f.items() if p!=2)
                if j in (1,2): shape='4p' if j==1 else '4p^2'
            g = shape+' rank '+str(r)
            key = (n,b)
            counts = groups.setdefault(g,Counter())
            counts['rows']+=1
            counts['classes']+=key not in classes
            counts['equality']+=s==0
            counts['gap_one']+=s==1
            classes.add(key)
            rows[key]+=1
            if w==1: power.append([label,r,v,s])
            if s==0: equality.append((key,label))
            assert s >= (shape=='other')
            # The stronger empirical lower envelope including high powers of 2.
            correction = -1 if a==2 else max(0,(a-1)//2)
            assert s>=w-1+correction
            h = f'v2(N)={a}'
            arity[h]+=1
            sharp[h]+=s==w-1+correction
            if h not in minima or s-w+1<minima[h][0]:
                minima[h]=(s-w+1,label)
            if s==0 or (a==1 and t%2):
                sample[label] = (n,r,m,t,v,s,f)
    assert len({k for k,l in equality})==len(equality)
    allen = Counter()
    eqs, covered = [], set()
    for source in inputs():
        for line in source.open():
            n,b,k,A,r,t = line.split()
            label=n+b+k
            if label not in sample: continue
            N,R,m,T,v,s,f=sample.pop(label)
            assert (N,R,T)==(int(n),int(r),int(t))
            ai=json.loads(A)
            disc=delta(*ai)
            if s==0:
                assert rows[N,b]==1 and T==1
                eqs.append([label,ai,R,m,disc])
            else:
                for p,j in f.items():
                    if j!=1: continue
                    x,h=abs(disc),0
                    while x%p==0: x//=p; h+=1
                    assert h>0
                    if not h%2: break
                else:
                    allen['rows']+=1
                    covered.add((N,b))
                    allen['gap_one']+=s==1
                    allen['rank_'+r]+=1
    assert not sample
    allen['classes']=len(covered)
    assert [l for key,l in equality]==[x[0] for x in eqs]
    stats=dict(certificate_sha256=digest,rows=len(seen),classes=len(classes),
               by_shape=groups,prime_powers=power,allen_1_2=allen,
               min_gap_minus_omega_plus_one={h:dict(rows=arity[h],attain=sharp[h],minimum=minima[h][0],witness=minima[h][1]) for h in sorted(minima)})
    (CACHE/'equality.gp').write_text('V='+json.dumps(eqs,separators=(',',':'))+';\n')
    print(json.dumps(stats,indent=2))
    (HERE/'sample.json').write_text(json.dumps(stats,indent=2)+'\n',newline='\n')

if __name__=='__main__':
    check()
