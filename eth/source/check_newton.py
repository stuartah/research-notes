"""Exact examples of group recovery with signed integer and Boolean thinning.

Use Python 3.10 or later with assertions enabled. The tests concern the
local reconstruction, not the large-parameter spectral bounds.
"""
from collections import defaultdict
from itertools import product
from math import comb
import json
import random


def choose(a, j):
    return comb(a, j) if a >= 0 else (-1)**j * comb(j-a-1, j)


def check_binomial():
    # Test every coefficient through w^14, including cancellations above
    # the polynomial degree and signed inputs with large absolute value.
    count = 0
    for a in list(range(-16, 17))+[-(1 << 65), (1 << 65) + 13]:
        for j, h in product(range(10), range(15)):
            lhs = sum(choose(a, b)*comb(b, j)*(-1)**(h-b)*choose(a-b, h-b)
                      for b in range(h+1))
            assert lhs == (choose(a, j) if h == j else 0)
            count += 1
    return count


def vecs(k,n):
    if not k:
        yield ()
        return
    for i in range(n+1):
        for v in vecs(k-1,n-i):
            yield (i,)+v


def add(a,b,mod):
    c = defaultdict(int, a)
    for t,v in b.items():
        c[t] = (c[t]+v)%mod
    return {t:v for t,v in c.items() if v}


def mul(a,b,mod,q,M):
    c = defaultdict(int)
    for (i,j,h),v in a.items():
        for (r,s,t),u in b.items():
            if i+r<=q and j+s<=q and h+t<=M:
                key = i+r,j+s,h+t
                c[key] = (c[key]+v*u)%mod
    return {t:v for t,v in c.items() if v}


def scan(seed, n, k, M, q, mod):
    rng = random.Random(seed)
    groups = [list(range(g,n,2)) for g in range(2)]
    rows = [[rng.randint(-6,5) for _ in groups[i%2]] for i in range(k)]
    if k and n:
        rows[0][0] = -7
    owner = [i%2 for i in range(M)]
    # The node polynomial is a product of M affine factors. Each factor
    # may depend on its own assignment, all measurements, and corrections
    # in z times arbitrary linear forms on the common Boolean coordinates.
    def coefficients(d):
        return [rng.randint(-3,3) for _ in range(d)]
    factors = [(coefficients(len(groups[g]))+coefficients(1),
                coefficients(k), [coefficients(n) for _ in range(q)])
               for g in owner]
    def dot(a,b):
        return sum(v*u for v,u in zip(a,b))
    def measure(i,x):
        return dot(rows[i], x)
    def times(a,b):
        return mul(a,b,mod,q,M)
    one = {(0,0,0):1}
    def prod(g,x,b,U):
        c = one
        for j,(a,m,d) in enumerate(factors):
            if owner[j] != g:
                continue
            e = {(0,0,0): (dot(a,x+(1,))+dot(m,b))%mod}
            for i,coef in enumerate(d):
                e[i+1,0,0] = dot(coef,U)%mod
            c = times(c,e)
        return c
    baseline = [0]*(q+1)
    for x in product(range(2),repeat=n):
        local = [tuple(x[i] for i in G) for G in groups]
        m = tuple(measure(i,local[i%2]) for i in range(k))
        c = times(prod(0,local[0],m,x),prod(1,local[1],m,x))
        for (i,_,_),v in c.items():
            baseline[i] = (baseline[i]+v)%mod
    out = {}
    pairs = negative = 0
    for U in product(range(2),repeat=n):
        u = sum(U)
        if u>min(M,q):
            continue
        for b in vecs(k,M-u):
            pairs += 1
            c = {(0,u,u+sum(b)):1}
            for g,G in enumerate(groups):
                local = {}
                for x in product(range(2),repeat=len(G)):
                    if any(xi<U[i] for xi,i in zip(x,G)):
                        continue
                    wt = sum(x)-sum(U[i] for i in G)
                    f = {(0,j,j):(-1)**j*comb(wt,j) for j in range(min(q,wt)+1)}
                    for i in range(g,k,2):
                        m = measure(i,x)
                        negative += int(m<0)
                        w = {(0,0,h):choose(m,b[i])*(-1)**h*choose(m-b[i],h)
                             for h in range(M+1)}
                        f = times(f,w)
                    local = add(local,times(f,prod(g,x,b,U)),mod)
                c = times(c,local)
            out = add(out,c,mod)
    assert pairs == sum(comb(n,u)*comb(M-u+k,k) for u in range(min(q,n,M)+1))
    recovered = [0]*(q+1)
    for (j,i,h),v in out.items():
        assert i<=j and i<=h
        recovered[j] = (recovered[j]+v)%mod
    assert recovered == baseline, (seed,n,k,M,q,mod,baseline,recovered)
    return pairs,negative


def run():
    totals = [0,0]
    cases = 0
    for n,k,M,q in [(0,0,0,0),(1,2,3,2),(4,0,3,2),(3,1,2,3),
                    (4,2,4,0),(4,2,4,2),(5,3,4,3),(6,2,5,2)]:
        for mod in (2,4,6,9,25,257):
            result = scan(1334+cases,n,k,M,q,mod)
            totals = [a+b for a,b in zip(totals,result)]
            cases += 1
    return dict(binomial_coefficients_checked=check_binomial(),grouped_jet_examples=cases,
                moduli=[2,4,6,9,25,257],joint_pairs=totals[0],
                negative_measurement_instances_across_local_scans=totals[1])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run Python with assertions enabled.')
    print(json.dumps(run(),indent=2))
