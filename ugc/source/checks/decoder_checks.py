"""Small exact checks for folded Fourier decoding, using Python 3.10+.

Run with assertions enabled. Each row fiber is Hom(F_2^2,F_2^2) with the
two columns packed consecutively. Test all folded maps into F_2^2. This
checks the pointwise inequality and frequency count for small dimensions,
independently of the asymptotic advice parameters or projection process.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json


def dot(a,b):
    return (a & b).bit_count() % 2


def fourier_sampler(f):
    # Draw sigma uniformly, then draw Phi by squared Walsh coefficients.
    # Accumulate integers with common denominator 4 * 16^2.
    samples = []
    for sigma in range(4):
        for phi in range(16):
            walsh = sum((-1)**(dot(sigma,f[x]) ^ dot(phi,x)) for x in range(16))
            if walsh:
                assert phi & 3 == sigma
                if sigma:
                    h = next(h for h in (1,2,3) if dot(h,sigma))
                    # Phi(h) has coordinates (1,answer).
                    answer = dot(h,phi>>2)
                    samples.append((sigma,phi>>2,answer,walsh**2))
                else:
                    assert phi == 0 and walsh**2 == 256
    assert sum(w for _,_,_,w in samples)==3*256
    return samples


def verify():
    # Z' is a line spanned by (1,0) or (1,1), or the whole plane.
    # A list records the allowed second coordinates of affine answers.
    domain = range(16)
    a = F(1,4)
    n, positive, sharp = 0,0,0
    for g in product(range(4),repeat=4):
        # All folded maps have f(x0,x1) = x0 + g(x1).
        f = [(x&3)^g[x>>2] for x in domain]
        samples = fourier_sampler(f)
        for allowed in [(0,),(1,),(0,1)]:
            def key(x):
                return tuple((x&3) ^ (b*(x>>2)) for b in allowed)

            def inside(s,t):
                # Both columns of the reverse frequency lie in Z'.
                return len(allowed)==2 or t==allowed[0]*s

            for sigma in (1,2,3):
                assert sum(inside(sigma,t) for t in range(4)) == 4**(len(allowed)-1)
            useful = F(sum(w for s,t,_,w in samples if inside(s,t)),1024)
            # For each nontrivial sigma, equal answers require
            # the independent first response to pick the sampled answer.
            agreement = F(sum(w for _,_,b,w in samples if b in allowed),1024*len(allowed))
            assert agreement >= useful/len(allowed)
            for k in product(range(4),repeat=len(allowed)):
                fiber = [x for x in domain if key(x)==k]
                counts = Counter(f[x] for x in fiber)
                p = F(len(fiber),16)
                assert p == F(1,4**len(allowed))
                for target in range(4):
                    q = F(counts[target],len(fiber))
                    bound = p*max(q-a,0)**2/a
                    assert useful >= bound/(1-a) >= bound >= 4*p*(q-2*a)
                    assert agreement >= bound/len(allowed)
                    n += 1
                    positive += (bound>0)
                    sharp += (useful==bound/(1-a) and bound>0)
    return dict(scope='Two-dimensional row space, answer space, and output.',
                folded_maps=256, allowed_column_subspaces=3,
                triples_of_map_slice_target=n, positive_quadratic_bounds=positive,
                equality_at_positive_bound_after_dividing_by_1_minus_a=sharp,
                checks=['Walsh folding and normalization', 'candidate frequency count',
                        'slice probability', 'quadratic and linear inequalities',
                        'independent-answer agreement lower bound'])


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run Python with assertions enabled.')
    print(json.dumps(verify(),indent=2))
