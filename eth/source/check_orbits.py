"""Small exact linear algebra checks for the swap-orbit measurement bounds.
Run with Python 3.10 or later and assertions enabled. No external packages.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb
import json


def rank(rows):
    """Rational row rank by sparse Gaussian elimination."""
    pivots = {}
    for row in rows:
        row = {x:F(y) for x,y in row.items() if y}
        while row:
            i = min(row)
            v = row[i]
            if i not in pivots:
                pivots[i] = {x:y/v for x,y in row.items()}
                break
            for x,y in pivots[i].items():
                val = row.get(x,0)-v*y
                if val:
                    row[x] = val
                elif x in row:
                    del row[x]
    return len(pivots)


def parity_interpolation(m,R):
    # g interpolates parity on a centered consecutive block of length d.
    d = min(R-1,m)
    a = (m-d)//2
    def g(j):
        value = F(0)
        for i in range(a,a+d):
            c = F((-1)**i)
            for b in range(a,a+d):
                if b!=i:
                    c *= F(j-b,i-b)
            value += c
        return value
    values = [g(j) for j in range(m)]
    f = [F(1)]
    for value in values:
        f.append(f[-1]-2*value)
    shift = (-1)**a - f[a]
    f = [v + shift for v in f]
    assert all(f[j]==(-1)**j for j in range(a,a+d+1))
    # Rth forward differences vanish for polynomials of degree <R.
    diffs = f
    for _ in range(R):
        diffs = [x-y for x,y in zip(diffs[1:],diffs)]
    assert all(x==0 for x in diffs)
    assert all(values[j]==(-1)**j for j in range(a,a+d))
    return values,f


def cube(m,R,stats):
    g,f = parity_interpolation(m,R)
    V = range(1<<m)
    # Walsh synthesis from the spectrum, without assuming the support bound.
    eig = [(-1)**b.bit_count()*f[b.bit_count()] for b in V]
    kernel = [sum((-1)**(x&b).bit_count()*eig[b] for b in V)/len(V)
              for x in V]
    K = [[kernel[x^y] for y in V] for x in V]
    stats['cube_spectra'] += 1
    for x,y in product(V,repeat=2):
        if (x^y).bit_count()<m-R+1:
            assert K[x][y]==0
        stats['cube_entries'] += 1
    A = [[int(x==y)-K[x][y] for y in V] for x in V]
    if m==0:
        assert A==[[0]]
        return A,0,0
    radius = (m-R)//2
    B = sum(comb(m-1,j) for j in range(radius+1))
    face_ranks = []
    for t in range(m):
        total = 0
        for bit in (0,1):
            face = [x for x in V if (x>>t)&1==bit]
            ball = [x for x in face if x.bit_count()-bit<=radius]
            assert len(ball)==B
            assert all(A[x][y]==int(x==y) for x,y in product(ball,repeat=2))
            # Face characters are indexed using the other m-1 coordinates.
            # Any one row determines the Fourier transform of the face kernel.
            base = face[0]
            mismatch = 0
            for b in V:
                if (b>>t)&1:
                    continue
                j = b.bit_count()
                observed = sum((-1)**(b&(base^y)).bit_count()*A[base][y]
                               for y in face)
                expected = 1-(-1)**j*g[j]
                assert observed==expected
                mismatch += int(expected!=0)
                stats['face_eigenvalues'] += 1
            # Independently compute the rational rank on each face.
            d = rank({y:A[x][y] for y in face} for x in face)
            assert d==mismatch and B<=d<=2*B
            stats['face_rank_checks'] += 1
            total += d
        assert 2*B<=total<=4*B
        face_ranks.append(total)
    assert len(set(face_ranks))==1
    return A,2*B,face_ranks[0]


def split_measurements(r,Q,R,cubes,stats):
    # Enumerate all r^(2Q) coordinates. Each is an ordered list of Q pairs.
    words = list(product(product(range(r),repeat=2),repeat=Q))
    blocks = {}
    for i,u in enumerate(words):
        key = tuple(tuple(sorted(p)) for p in u)
        bits = [int(a>d) for a,d in u if a!=d]
        x = sum(b<<j for j,b in enumerate(bits))
        blocks.setdefault(key,{})[x] = i
    rows = [{} for _ in words]
    bound = [0]*Q
    predicted = [0]*Q
    for orbit,ix in blocks.items():
        m = sum(a!=b for a,b in orbit)
        assert set(ix)==set(range(1<<m))
        A,lower,actual = cubes[m,R]
        for x,i in ix.items():
            rows[i] = {ix[y]:v for y,v in enumerate(A[x]) if v}
        for t,(a,b) in enumerate(orbit):
            if a!=b:
                bound[t] += lower
                predicted[t] += actual
    assert len(words)==r**(2*Q)
    # Direct off-local block ranks. No orbit grouping in the rank routine.
    for t in range(Q):
        observed = 0
        for a in range(r):
            observed += rank(
                {j:v for j,v in rows[i].items() if words[j][t][0]==a}
                for i,u in enumerate(words) if u[t][1]!=a)
            stats['source_block_ranks'] += 1
        count = 0
        for m in range(1,Q+1):
            ways = comb(Q-1,m-1)*comb(r,2)**m*r**(Q-m)
            B = sum(comb(m-1,j) for j in range((m-R)//2+1))
            count += ways*2*B
        assert count==bound[t] and count<=observed==predicted[t]<=2*count
        stats['node_checks'] += 1
    stats['full_arrays'] += 1
    stats['array_coordinates'] += len(words)


def run():
    stats = Counter()
    cubes = {(m,R):cube(m,R,stats) for m in range(7) for R in range(1,8)}
    for r,maxQ in [(2,4),(3,3),(4,2)]:
        for Q in range(1,maxQ+1):
            for R in range(1,Q+2):
                split_measurements(r,Q,R,cubes,stats)
    return dict(cube_m=[0,6],cube_R=[1,7],array_max_Q={'2':4,'3':3,'4':2},
                array_R='1 to Q+1 inclusive',checks=stats)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run Python with assertions enabled.')
    print(json.dumps(run(),indent=2))
