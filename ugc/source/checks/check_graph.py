"""Finite checks for the UGC double cover, cloud graphs and high detection.
Python 3.10 or later, standard library only. Run without optimization.
All pass/fail comparisons are exact. No full hardness reduction is run.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
import json
import random


def double_cover():
    # K = V = F_2^2, P = (intercept, slope), L = F_2^2. A folded
    # response is a table lambda[slope] + intercept (binary XOR here).
    # The intercept cancels. Keep loops and parallel constraints.
    strategies = list(product(range(4), repeat=4))
    cases = 0
    for a in range(4):
        events = [(v, v ^ (a*j), a*i)
                  for v, i, j in product(range(4), range(2), range(2))]

        def score(f, g):
            return sum(f[v] == g[w] ^ t for v, w, t in events)

        self_values = [score(f, f) for f in strategies]
        best = 0
        for i, f in enumerate(strategies):
            for j, g in enumerate(strategies):
                val = score(f, g)
                assert 2*val <= self_values[i]+self_values[j]
                best = max(best, val)
                cases += 1
        assert max(self_values) == best
    return dict(folded_labelings=len(strategies), perturbations=4,
                ordered_pairs_times_perturbations=cases)


def slots(a, m):
    # Polynomial-basis fields of sizes used below, with phi the
    # coefficient of 1 in this basis.
    modulus = {2: 3, 4: 7, 8: 11, 16: 19, 64: 67}[m]

    def times(x, y):
        p = 0
        while y:
            if y & 1:
                p ^= x
            x <<= 1
            if x >= m:
                x ^= modulus
            y >>= 1
        return p

    assert all(len({times(x, y) for y in range(m)}) == m for x in range(1, m))
    q = 2**a
    mix = []
    for x in range(m):
        row = []
        for y in range(m):
            bitword, power = 0, x
            for i in range(a):
                bitword |= (times(y, power) & 1) << i
                power = times(power, x)
            row.append(bitword)
        mix.append(row)
    for z in range(1, q):
        # Each row in the Walsh block is a sign vector. Compute row
        # Gram entries via Hamming distance of the packed bit masks.
        rows = [sum(((z & b).bit_count() % 2) << i for i, b in enumerate(row))
                for row in mix]
        for u in rows:
            assert rows.count(u) <= a
            assert all(v == u or 2*(u ^ v).bit_count() == m for v in rows)
    return [[mix[x][y] ^ r ^ s for y in range(m) for s in range(q)]
            for x in range(m) for r in range(q)]


def clouds():
    blocks = 0
    for a, m in product(range(1, 5), (2, 4, 8, 16)):
        data = slots(a, m)
        q = 1 << a
        assert all(row.count(t) == m for row in data for t in range(q))
        assert all(col.count(t) == m for col in zip(*data) for t in range(q))
        blocks += q-1
    cases = 0
    for m, size in ((2, 4), (4, 2)):
        data = slots(1, m)
        N = 2*m
        maps = list(product(range(size), repeat=N))
        # A permutation on the right can be absorbed into g. Each
        # binary slot has N^2/2 edges. Check the actual discrepancy.
        for f in maps:
            for g in maps:
                diff = [0, 0]
                for i, b in enumerate(f):
                    for j, c in enumerate(g):
                        diff[data[i][j]] += int(b == c)
                assert m*(diff[0]-diff[1])**2 <= N**4
                cases += 2

    rng = random.Random(136550)
    # Both examples use h=3, tau=1/2, q=8 and m=64.
    q, m, size = 8, 64, 4
    data = slots(3, m)
    N = q*m
    assert all(row.count(t) == m for row in data for t in range(q))
    weighted = 0
    densities = []
    for weights in ((F(1, 3), F(1, 7), F(11, 21), F(0)),
                    (F(1, 4), F(1, 4), F(1, 8), F(3, 8))):
        counts = [int(q*w) for w in weights]
        order = sorted(range(4), key=lambda i: counts[i]-q*weights[i])
        for i in order[:q-sum(counts)]:
            counts[i] += 1
        assert sum(counts) == q and (weights[-1] or counts[-1] == 0)
        assert sum(abs(w-F(n, q)) for w, n in zip(weights, counts)) <= F(1, 2)
        owner = [i for i, n in enumerate(counts) for _ in range(n)]
        permutations = [(0, 1, 2, 3), (1, 2, 3, 0), (3, 2, 1, 0)]
        densities.append(str(F(q-counts[-1], q)))
        for case in range(12):
            if case < 4:
                f = [case]*N
                g = [case ^ 1]*N
            else:
                f = rng.choices(range(size), k=N)
                g = rng.choices(range(size), k=N)
            images = [[perm[b] for perm in permutations]+[-1] for b in f]
            actual = sum(images[i][owner[data[i][j]]] == g[j]
                         for i in range(N) for j in range(N))
            ideals = [sum(f.count(b)*g.count(perm[b]) for b in range(size))
                      for perm in permutations]
            rounded = sum(F(n, q)*v for n, v in zip(counts, ideals))
            original = sum(w*v for w, v in zip(weights, ideals))
            assert abs(actual-original)*2 <= N**2
            assert abs(actual-rounded)*4 <= N**2
            if case < 4:
                assert actual == rounded
            weighted += 1
    return dict(walsh_blocks=blocks, exhaustive_slot_labeling_cases=cases,
                weighted_parallel_checks=weighted, seed=136550,
                weighted_normalization=N**2, retained_fractions=densities)


def high_detection():
    cases = 0
    for den in (73, 4161, 1048577, 2**24):
        theta = F(1, den)
        w = [F(1,2**i) for i in range(17)]
        for j in range(31):
            h = 1-(1-3*theta)**j/2
            for i, miss in enumerate(w):
                assert miss <= h**i
                cases += 1
            w = [F(1)] + [w[i]+3*i*theta*(w[i-1]-w[i]) for i in range(1,17)]
    examples = []
    for p, delta, expected in [(F(1,2), F(1,2), 33), (F(1,5), F(1,100), 1495)]:
        def upper(n):
            return (1-p**3/2)**n+F(n+2,2**(3*n))
        assert upper(expected) <= delta/4 < upper(expected-1)
        assert F(1,2**(expected-1)) < delta/2
        examples.append(expected)
    for r in range(4,129):
        assert 8*(6*r+3) <= 2**(3*r)
        assert 3*r*(r+2)+2**(r+1) <= 2**(2*r+1)
    return dict(scalar_cases=cases, sufficient_ranks=examples, error_budget_cases=125)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use Python with assertions enabled.')
    print(json.dumps(dict(double_cover=double_cover(), clouds=clouds(),
                          high_detection=high_detection()), indent=2))
