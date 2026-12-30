"""Check this release offline with Python 3.10 or later."""
import csv
import gzip
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O so all verification checks are enabled.")
ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
sys.path.insert(0, str(ROOT / 'code'))
from sample import factors, v2, spf, delta


def load(file):
    return json.loads(file.read_text(encoding='utf8'))


def verify_hashes():
    manifest = load(ROOT / 'manifest.json')
    for name, digest in manifest['sha256'].items():
        path = (ROOT / name).resolve()
        assert path.is_relative_to(ROOT) and path.is_file(), name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, name
    zen = load(ROOT / '.zenodo.json')
    assert zen['version'] == manifest['version'] and zen['title'] == manifest['title']
    assert len(load(DATA / 'source_manifest.json')['files']) == 100
    print('Verified', len(manifest['sha256']), 'SHA-256 hashes.', flush=True)


def census():
    file = DATA / 'certificate.csv.gz'
    sample = load(DATA / 'sample.json')
    raw_hash = hashlib.sha256(gzip.decompress(file.read_bytes())).hexdigest()
    assert raw_hash == sample['certificate_sha256'] == '7cbf0c83ee784661ca008f9046de3240abd65afa51f01c8dbb9948ff7df584e0'
    classes, groups, sharp, seen = Counter(), {}, {}, set()
    minima, levels, at_min = {}, Counter(), Counter()
    with gzip.open(file, 'rt', encoding='ascii', newline='') as handle:
        rows = csv.reader(handle)
        assert next(rows) == 'label conductor class curve rank torsion_order modular_degree v2_degree slack'.split()
        for label,N,B,k,R,T,M,V,G in rows:
            n,r,t,m,v,gap = map(int, (N,R,T,M,V,G))
            assert 4 <= n < 500000 and spf[n] != n and r >= 2
            assert label == N+B+k and label not in seen and v2(m) == v and gap == v-r
            seen.add(label)
            primes = factors(n)
            a = primes.get(2,0)
            shape = 'other'
            if a == 2 and len(primes) == 2:
                e = next(e for p,e in primes.items() if p != 2)
                shape = {1:'4p',2:'4p^2'}.get(e, 'other')
            group = groups.setdefault(f'{shape} rank {r}', Counter())
            group['rows'] += 1
            group['classes'] += (n,B) not in classes
            classes[n,B] += 1
            group['equality'] += gap == 0
            group['gap_one'] += gap == 1
            assert gap >= (shape == 'other')
            if gap == 0:
                assert t == 1
                sharp[label] = (n,B,r,m)
            z = gap - len(primes) + 1
            levels[a] += 1
            if a not in minima or z < minima[a][0]:
                minima[a] = (z,label)
                at_min[a] = 0
            at_min[a] += z == minima[a][0]
    assert len(seen) == sample['rows'] == 356940 and len(classes) == sample['classes'] == 286736
    assert groups == sample['by_shape'] and len(sharp) == 167
    assert {f'v2(N)={a}':dict(minimum=z,witness=l,rows=levels[a],attain=at_min[a])
            for a,(z,l) in minima.items()} == sample['min_gap_minus_omega_plus_one']
    cubics = load(DATA / 'cubics.json')
    assert {row[0] for row in cubics} == set(sharp)
    assert {label for h,ls in load(DATA / 'manin.json').values() for label in ls} == set(sharp)
    for label,A,r,m,disc,*rest in cubics:
        n,B,R,M = sharp[label]
        assert classes[n,B] == 1 and (r,m) == (R,M)
        assert delta(*A) == disc and abs(disc) == 4*n
    print('Verified 356,940 rows in 286,736 classes, 167 equality cases and the conductor counts.', flush=True)


def screens():
    rows = []
    for n,b,A,r,m,q,ap,N,lo,hi,real,gap in load(DATA / 'inert.json'):
        assert N == n*q*q and q%4 == 3 and spf[q] == q and n%q and ap%2
        assert r == v2(m) and gap == v2(m*(q-1)*((q+1)**2-ap*ap))-hi
        rows.append((N,lo,hi,gap))
    assert len(rows) == 405
    for p,k,A,lo,hi,s,m,gap in load(DATA / 'squares.json'):
        assert spf[p] == p and abs(delta(*A)) == p**k
        assert (hi>=2) == bool(m) and gap == (v2(m)-hi if m else None)
        rows.append((p*p,lo,hi,gap))
    assert len(rows) == 609
    for level,(A,n,lo,hi,m,v) in load(DATA / 'rank4.json').items():
        assert n == int(level) and v2(m) == v and lo == hi == 4
        rows.append((n,lo,hi,v-hi))
    assert len(rows) == 615 and len({r[0] for r in rows}) == 501
    assert all(n>500000 and 0<=lo<=hi and (hi<2 or gap>=1) for n,lo,hi,gap in rows)
    assert sum(lo>=2 for n,lo,hi,gap in rows) == 40
    assert sum(lo>=2 and gap==1 for n,lo,hi,gap in rows) == 25
    assert sum((lo,hi)==(0,2) for n,lo,hi,gap in rows) == 13
    print('Recounted the 615 numerical screens. This does not certify the numerical degrees.', flush=True)


def interval_checks():
    """Recheck the recorded enclosures with exact rational arithmetic."""
    from fractions import Fraction
    import re
    from ranks import check_points

    def bounds(text):
        mid, radius = text.removeprefix('[').removesuffix(']').split(' +/- ')
        x, eps = Fraction(mid), Fraction(radius)
        assert eps >= 0
        return x-eps, x+eps

    def check(record, level, model, rank, expected):
        assert (record['N'],record['A'],record['rank']) == (level,model,rank)
        lo, lo_top = bounds(record['lower'])
        hi_bot, hi = bounds(record['upper'])
        m = record['degree']
        assert m == expected and v2(m) == record['valuation']
        assert m-1 < lo <= lo_top < m < hi_bot <= hi < m+1, level
        # Each possible rational prime-degree isogeny needs a stable line.
        remaining = {2,3,5,7,11,13,17,19,37,43,67,163}
        a,b,c,d,e = model
        for p,ap,removed in record['isogeny']:
            assert p>=2 and spf[p]==p and delta(*model)%p
            count = sum((y*y+a*x*y+c*y-x**3-b*x*x-d*x-e)%p==0
                        for x in range(p) for y in range(p))
            assert p-count == ap
            for ell in removed:
                assert p!=ell and all((t*t-ap*t+p)%ell for t in range(ell))
                remaining.remove(ell)
        assert not remaining
        assert re.fullmatch('[0-9a-f]{64}',record['traces'])

    models = {l:(int(re.match(r'\d+',l)[0]),A,r,m)
              for l,A,r,m,*_ in load(DATA/'cubics.json')}
    four = {l:(N,A,r,m) for l,(A,N,r,hi,m,v) in load(DATA/'rank4.json').items()}
    squares = {str(p):(p*p,A,r,m)
               for p,h,A,r,hi,c,m,g in load(DATA/'squares.json') if r>=2}
    report = load(DATA/'check_degree.json')
    counts = report['batch']
    assert [len(group) for group in (models,four,squares)] == [167,6,14]
    for group,expected in [('equality',models),('rank4',four),('squares',squares)]:
        data=load(DATA/('tame_'+group+'.json'))
        assert set(data)==set(expected) and counts[group]['count']==len(data)
        for label,row in data.items():
            check(row,*expected[label])
            if group=='squares':
                a,b,c,d,e=row['A']
                T=[0,a*a+4*b,0,8*(a*c+2*d),16*(c*c+4*e)]
                pts=[]
                for u,v,w,z in row['points']:
                    x,y=Fraction(u,v),Fraction(w,z)
                    X,Y=4*x,4*(2*y+a*x+c)
                    pts.append([X.numerator,X.denominator,Y.numerator,Y.denominator])
                assert len(pts)==row['rank']
                assert check_points(T,pts,delta(*T))==row['independence']
        gaps=[v['valuation']-v['rank'] for v in data.values()]
        assert counts[group]==dict(count=len(data),primes=sum(v['primes'] for v in data.values()),
                                   min_gap=min(gaps),max_gap=max(gaps))
        if group=='squares':assert gaps.count(1)==5
    other=load(DATA/'rank4_certified.json')
    assert set(other)==set(four)
    for key,row in other.items():
        check(row,*four[key])
    assert counts['equality']['primes']==17181755
    assert sum(x['length'] for x in report['integer'])==320254
    assert sum(x['moments'] for x in report['integer'])==33840
    ordinary=load(DATA/'ordinary.json')
    total=ordinary.pop('total')
    assert total=={k:sum(row[k] for row in ordinary.values()) for k in total}
    assert total==dict(rows=136730,direct=123048,tight=41485)
    print('Verified 193 recorded intervals on 187 curves and all prime-isogeny exclusions.', flush=True)
    print('Recomputing the intervals and the ordinary subset requires the separate scripts.', flush=True)


if __name__ == '__main__':
    verify_hashes()
    census()
    screens()
    interval_checks()
    for name in ('ranks','witnesses','gaussian','rank4_twists','last_twist'):
        subprocess.run([sys.executable, '-B', str(ROOT/'code'/(name+'.py'))], check=True)
    print('All offline checks passed.')
