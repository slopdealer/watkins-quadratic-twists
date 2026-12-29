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


if __name__ == '__main__':
    verify_hashes()
    census()
    screens()
    for name in ('ranks','witnesses','gaussian'):
        subprocess.run([sys.executable, '-B', str(ROOT/'code'/(name+'.py'))], check=True)
    print('All offline checks passed.')
