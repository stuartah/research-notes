"""Small reproducible examples for version 1.1. No external packages."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter
from math import prod
from random import Random
import json
from row_checks import character as chi, restriction_fibers, odd_split_telescoping
import folding_checks
import tree_decoder

if not __debug__:
    raise SystemExit("Run without -O. Assertions implement the checks.")


def hashing():
    # All four functionals on F_2^2 include zero and pairs with identical sums.
    rng = Random(15)
    count = 0
    for s in (1, 2):
        h = 2**s
        for _ in range(80):
            c = [[[rng.randrange(-2, 3) for _ in range(2)] for z in range(h)]
                 for q in range(4)]
            w = [sum(x*x for v in row for x in v) for row in c]
            mass = sum(w)
            delta = F(mass**2-sum(t*t for t in w), h)
            sums, maxima, centered = [], [], []
            for L, *J in product(range(4), repeat=s+1):
                shifts = [sum(((q & j).bit_count() % 2) << i for i, j in enumerate(J))
                          for q in range(4)]
                norms, cross = [], []
                for z in range(h):
                    vectors = [c[q][z ^ shifts[q]] for q in range(4)]
                    u2 = sum(sum(chi(q,L)*vectors[q][i] for q in range(4))**2
                             for i in range(2))
                    norms.append(u2)
                    cross.append(u2-sum(x*x for v in vectors for x in v))
                sums.append(sum(norms))
                maxima.append(max(norms))
                centered.append(sum(x*x for x in cross)-F(sum(cross)**2,h))
            assert F(sum(sums),len(sums)) == mass
            assert sum(centered)/len(centered) <= 2*delta
            # Square twice, handling a negative left side before each squaring.
            gap = max(0,F(sum(maxima),len(maxima))-max(w))
            assert max(0,gap**2-3*delta)**2 <= 8*delta**2
            count += 1
    return count


def nested_spaces():
    # Compare the joint TV to the marginal TV in ambient dimension four.
    points = range(1,16)
    planes = sorted({tuple(sorted((a,b,a^b))) for a,b in combinations(points,2)})
    assert len(planes) == 35
    first, second = Counter(), Counter()
    for L in planes:
        for q in L:
            first[q,L] = F(1,3*len(planes))
    for V in (7,11,13,14):
        inside = [L for L in planes if all(x & V == x for x in L)]
        for L in inside:
            for q in L:
                second[q,L] += F(1,12*len(inside))
    def marginal(law,L):
        return sum(law[q,L] for q in L)
    tv = sum(abs(first[x]-second[x]) for x in first)/2
    assert tv == sum(abs(marginal(first,L)-marginal(second,L)) for L in planes)/2
    # Transfer function of range length one. The chosen space depends only on q.
    def transfer(q,L):
        if q > 7 or any(x > 7 for x in L):
            return F(0)
        return int((q+sum(L)) % 3 == 0)-F(1,8)
    assert abs(sum((first[x]-second[x])*transfer(*x) for x in first)) <= tv
    trials = 0
    for k in range(2,12):
        for q in range(k):
            assert F((2**k-1)*(2**q-1),2**(3*k)-1) <= F(2**q,2**(2*k))
            for ell in range(q+1,k+1):
                for i in range(3*k-ell):
                    p = prod(F(2**(3*k-q-i)-2**j,2**(3*k-q)-2**j)
                             for j in range(ell-q))
                    assert p >= F(1,2**(1+i*(ell-q)))
                    trials += 1
    return dict(planes=len(planes),joint_TV=str(tv),ratio_trials=trials)


def decoding():
    trials = 0
    for n,c,T in [(1,0,2),(1,2,3),(2,1,3),(2,2,2)]:
        p0 = F(1,2**(n*c))
        abort = 0
        scores,success = [],[]
        for blocks in product(range(2**(n*c)),repeat=T):
            abort += 0 not in blocks
            # Two possible incoming edges. Conditional masses vary with context.
            rows = [[F((sum(blocks)+i+e*i)%5,12) for i in range(3)] for e in (0,1)]
            weights = [F(1,3), F(2,3)]
            avg = [sum(w*r[i] for w,r in zip(weights,rows)) for i in range(3)]
            best = max(range(3),key=avg.__getitem__)
            assert sum(avg)<=1 and max(avg)**2<=sum(x*x for x in avg)<=max(avg)
            scores.append(max(avg))
            success.append(sum(w*r[best] for w,r in zip(weights,rows)) if 0 in blocks else 0)
        assert F(abort,len(scores)) == (1-p0)**T
        assert sum(success) >= sum(scores)-abort
        trials += len(scores)
    return trials


def walsh():
    # Test actual conditional-expectation choices, including weights 0 and 1.
    total = 0
    for M in (2,4,8,16):
        theta = F(1,4)
        for w in (F(0),F(1,7),F(1,2),F(5,6),F(1)):
            factors = {(x,s): F(1) for x in range(M) for s in (-1,1)}
            bits = []
            for g in range(M):
                def extend(b):
                    return {(x,s):v*(1+theta*s*chi(x,g)*(b-w))
                            for (x,s),v in factors.items()}
                b = min([i for i in (0,1) if (w if i else 1-w)],
                        key=lambda i:sum(extend(i).values()))
                new = extend(b)
                assert sum(new.values())<=sum(factors.values())
                factors = new
                bits.append(b)
            D = max(abs(sum(chi(x,g)*(bits[g]-w) for g in range(M))) for x in range(M))
            assert D/M <= 4*theta*w+2*M.bit_length()/(theta*M)
            assert abs(M*sum(bits)-w*M*M)<=M*D
            if M<=4:
                for labels in product((0,1),repeat=2*M):
                    error = sum(bits[x^y]-w for x,y in product(range(M),repeat=2)
                                if labels[x]!=labels[M+y])
                    assert abs(error)<=M*D
                    total += 1
    return total


def mixture():
    # Average conditional noise stabilities. A fresh rho per entry changes degree two.
    law = [(F(-3,4),F(6,7)),(F(1),F(1,7))]
    assert sum(r*w for r,w in law)==F(-1,2)
    assert sum(r**2*w for r,w in law)!=F(1,4)
    for f in product((-1,0,1),repeat=4):
        fourier = [F(sum(chi(q,x)*f[x] for x in range(4)),4) for q in range(4)]
        spectral = sum(w*r**q.bit_count()*a*a for r,w in law for q,a in enumerate(fourier))
        direct = sum(F(f[x]*f[y],4)*w*((1-r)/2)**(x^y).bit_count()
                     *((1+r)/2)**(2-(x^y).bit_count())
                     for r,w in law for x,y in product(range(4),repeat=2))
        assert spectral==direct
    return 81


if __name__ == '__main__':
    folding_checks.main()
    print(json.dumps(dict(hash_arrays=hashing(),row_fibers=restriction_fibers(),
                          split=odd_split_telescoping(),nested=nested_spaces(),
                          decoder_contexts=decoding(),tree_decoder=tree_decoder.check(),
                          walsh_cuts=walsh(),
                          mixture_functions=mixture()),indent=2))
