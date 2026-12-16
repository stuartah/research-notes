"""Exact one-gate decoder check for s=2, m=n=T=1 (empty context)."""
from fractions import Fraction as F
from itertools import product


def word_indices(d):
    # Affine rows use the low bit for the constant. Evaluation at x
    # is represented by the dual vector 2*x+1.
    size = 1 << (d+1)
    for rows in product(range(size), repeat=4):
        gate = []
        for x in range(1 << d):
            a, b, c, e = ((row & (2*x+1)).bit_count() % 2 for row in rows)
            gate.append((a ^ c, (a ^ b) + 2*(c ^ e)))
        yield gate


def words(gates, table):
    return [tuple(1-2*(sign ^ ((table >> slot) & 1)) for sign, slot in gate)
            for gate in gates]


def walsh(values):
    out = list(values)
    h = 1
    while h < len(out):
        for start in range(0, len(out), 2*h):
            for i in range(start, start+h):
                a, b = out[i], out[i+h]
                out[i], out[i+h] = a+b, a-b
        h *= 2
    return out


def masses(coeffs, d, scale=1):
    size = 1 << (d+1)
    totals = [0]*(1 << d)
    for i, value in enumerate(coeffs):
        if not value:
            continue
        a, b, c, e = ((i >> (j*(d+1))) & (size-1) for j in range(4))
        q = a ^ b
        assert q == c ^ e and q & 1
        totals[q >> 1] += value**2
    return [F(v, (scale*len(coeffs))**2) for v in totals]


def check():
    # A single left and right question, with two parallel affine edges
    # of weights 1/3 and 2/3. Each projection has fibers of size two.
    edges = [(1, (0, 1, 0, 1)), (2, (1, 1, 0, 0))]
    left, right = list(word_indices(2)), list(word_indices(1))
    cuts = [lambda w: w[0], lambda w: w[0]*w[1]*w[2],
            lambda w: 1 if sum(w[:3]) > 0 else -1]
    for cut in cuts:
        lm, avg, smoothed = [F(0)]*4, [F(0)]*2, [F(0)]*2
        for table in range(16):
            for i, v in enumerate(masses(walsh(map(cut, words(left, table))), 2)):
                lm[i] += v/16
            sample = words(right, table)
            mix = [F(0)]*len(sample)
            for weight, pi in edges:
                coeff = walsh(cut(tuple(w[j] for j in pi)) for w in sample)
                for q, v in enumerate(masses(coeff, 1)):
                    avg[q] += weight*v/48
                for i, v in enumerate(coeff):
                    # Independent row retention r=1/2.
                    degree = sum(bool((i >> (2*j)) & 3) for j in range(4))
                    mix[i] += F(weight*v, 3*(2**degree))
            for q, v in enumerate(masses(mix, 1)):
                smoothed[q] += v/16
        assert sum(lm) == sum(avg) == 1
        assert all(v <= a for v, a in zip(smoothed, avg))
        for q in range(2):
            success = sum(F(weight, 3)*lm[x] for weight, pi in edges
                          for x in range(4) if pi[x] == q)
            assert avg[q] <= 8*success
        best = max(range(2), key=avg.__getitem__)
        assert avg[best] >= max(smoothed)
    return dict(cuts=len(cuts), tables=16, left_rows=len(left), right_rows=len(right))
