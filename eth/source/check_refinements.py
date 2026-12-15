"""Small exact checks for proposed refinements to the spectral ETH reading note.

Run with Python 3.10+ using python3 source/check_refinements.py. Output goes to stdout.
These are finite checks, not a SAT implementation or a general proof.
"""
from math import comb, log, log2, exp, ceil, sqrt, prod
import json
import itertools
import random


def check_placement():
    rng = random.Random(261215)
    cases = incidences = groups = 0
    for r, Q in [(2, 1), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2), (5, 2)]:
        L = r**Q
        D = L**2
        words = []
        for tail in itertools.product(range(r), repeat=Q-1):
            for a in range(r):
                words.append(tuple((a+b) % r for b in (0,)+tail))
        assert len(set(words)) == L == len(words)
        for n in [D, D+1, D+r-1, D+L+1, 2*D+3]:
            for trial in range(6):
                # Union of three partitions. Some factors deliberately use repeated schedules.
                E = []
                for repeat in range(3):
                    order = list(range(n))
                    if not trial:
                        order.sort(key=lambda i:i%L)
                    else:
                        rng.shuffle(order)
                    pos = 0
                    while pos < n:
                        width = 3 if trial < 3 else rng.randint(1, 3)
                        E.append(order[pos:pos+width])
                        pos += width
                E = list(dict.fromkeys(tuple(sorted(e)) for e in E))
                loads = [[0]*L for _ in range(L)]
                for e in E:
                    A = set(v%L for v in e)
                    vals = [sum(loads[a][j] for a in A) for j in range(L)]
                    j = vals.index(min(vals))
                    assert L * vals[j] <= 9 * ceil(n/L)
                    for v in e:
                        loads[v%L][j] += 1
                        incidences += 1
                h = max(max(x) for x in loads)
                assert h*L <= 9*ceil(n/L)+3*L
                if L >= 9:
                    assert D*h <= 13*n
                for t in range(Q):
                    for a in range(r):
                        size = sum(words[v%L][t] == a for v in range(n))
                        assert n//r <= size <= ceil(n/r)
                        groups += 1
                cases += 1
    return dict(placements=cases, incidences=incidences, group_sizes=groups, seed=261215)


def check_support():
    # Enumerate all tensor basis elements and restrict each to a fixed coordinate's group.
    basis = restrictions = 0
    for r,Q in [(2,1),(2,3),(2,5),(3,3),(3,4),(4,2)]:
        local = [((a,a,1),) for a in range(r)]
        for a,b in itertools.combinations(range(r), 2):
            local += [((a,b,1),(b,a,sign)) for sign in [-1,1]]
        for psi in itertools.product(local, repeat=Q):
            basis += 1
            terms = [(tuple(a for a,b,sign in slot), prod(sign for a,b,sign in slot))
                     for slot in itertools.product(*psi)]
            for t in range(Q):
                assert len({word[t] for word,val in terms}) <= 2
                for g in range(r):
                    row = [val for word,val in terms if word[t] == g]
                    assert sum(abs(x) for x in row) <= 2**(Q-1)
                    lo = sum(min(0,x) for x in row)
                    hi = sum(max(0,x) for x in row)
                    assert hi-lo+1 <= 2**(Q-1)+1
                    restrictions += 1
    return dict(tensor_basis_vectors=basis, group_restrictions=restrictions)


def check_minimality():
    # Exact integer left inverse on the low-weight Boolean ball. The square minor
    # itself is unit lower triangular when ordered by increasing weight.
    minors = monomial_tests = 0
    for n in range(8):
        for q in range(n+2):
            ball = sorted((x for x in range(2**n) if x.bit_count()<=q), key=int.bit_count)
            assert len(ball) == sum(comb(n,j) for j in range(min(n,q)+1))
            for i,u in enumerate(ball):
                assert all(int((u&e)==e) == int(u==e) for e in ball[i:])
            minors += 1
            for x in range(2**n):
                def weight(u):
                    b = x.bit_count()-u.bit_count()
                    k = q-u.bit_count()
                    return 1 if b == 0 else (-1)**k*comb(b-1,k)
                row = [(u,weight(u)) for u in ball if (u&x)==u]
                for e in ball:
                    assert sum(w for u,w in row if (u&e)==e) == int((x&e)==e)
                    monomial_tests += 1
    return dict(unit_triangular_minors=minors, exact_monomial_tests=monomial_tests)


def rates(s=64):
    def entropy(a):
        return -a*log2(a)-(1-a)*log2(1-a)
    tau = s**(-6)
    r,Q = s*s,s**4//2
    R = ceil(sqrt(2*Q*log(26*s**6)))
    # Round the lower endpoint to the nearest integer to mu-(R-1)/2.
    # The nearest excluded point is then at least R/2 away.
    assert Q >= 6*R and R >= 32 and 2*exp(-R*R/(2*Q)) <= tau/13
    assert (R-1)**2 < 2*Q*log(26*s**6) <= R**2
    assert 2*Q*log2(r) <= 2*s**4*log2(s)
    old = [entropy(3/s), 2/s, 2*tau*(1+2*s**4*log2(s))]
    # In the v1 term log2(2D+1), log2(2D) agrees to machine precision.
    new = [entropy(3*R/Q), 1/r, 2*tau*Q]
    return dict(s=s,Q=Q,R=R,r=r, tau=tau, tail_bound=2*exp(-R**2/(2*Q)),
                tail_target=tau/13, old_terms=old, new_terms=new, old_rate=sum(old),
                new_rate=sum(new), order=["entropy","group","measurement"],
                log2_D=2*Q*log2(r), comment="Floating estimates for the fixed certificate. The v1 measurement term uses log2(2D) to double precision.")


def spectral_example():
    """Check actual spectral matrices, grouping, recovery, and interpolation.
    The small orders are outside the asymptotic concentration assumptions.
    Single array copy, eight variables, positive clauses, least significant bit first.
    The bound on the polynomial degree is M*(R-1) = 20 in this test.
    """
    from itertools import product, combinations
    from fractions import Fraction as F
    from math import comb
    from collections import Counter, defaultdict
    Q, R, N, p = (4, 3, 8, 5)
    e = ((0, 2, 4), (1, 3, 5), (6, 7), (0, 1))
    a = (0, 15, 1, 14, 2, 13, 3, 12)
    d = (15, 0, 12, 7)
    I = [(k, v) for k, vs in enumerate(e) for v in vs]
    labels = [(a[v], d[k]) for k, v in I]
    assert len(set(labels)) == len(labels)
    M = len(I)
    q = M * (R - 1) // Q
    J = q + 1
    mod = 5 ** 4

    def Krow(u):
        # V times (I - 2W + 4 binom(W, 2)) via permutation matrices.
        aa, dd = u

        def pi(S):
            h = sum((1 << t for t in S)) & (aa ^ dd)
            return (dd ^ h, aa ^ h)
        acc = Counter({pi([]): 1})
        for i in range(Q):
            acc[pi([])] -= 1
            acc[pi([i])] += 1
        for i, j in combinations(range(Q), 2):
            acc[pi([])] += 1
            acc[pi([i])] -= 1
            acc[pi([j])] -= 1
            acc[pi([i, j])] += 1
        return {v: w for v, w in acc.items() if w}
    K = {u: Krow(u) for u in product(range(16), repeat=2)}
    assert all(((v[0] ^ u[1]).bit_count() <= R - 1 for u in K for v in K[u]))

    def psi(h, u):
        val = 1
        for t, s in enumerate(h):
            xx = u[0] >> t & 1
            yy = u[1] >> t & 1
            if s < 2:
                if xx != s or yy != s:
                    return 0
            elif xx == yy:
                return 0
            elif s == 3 and xx:
                val *= -1
        return val

    # Tensor eigenbasis and the exact spectral error.
    B = []
    for h in product(range(4), repeat=4):
        j = h.count(3)
        if j < 3:
            continue
        norm = 2 ** (h.count(2) + j)
        eig = (-1) ** j * (1 - 2 * j + 4 * comb(j, 2))
        B.append((h, F(1 - eig, norm), {u: psi(h, u) for u in K}))
    assert len(B) == 13
    for u in K:
        for v in K:
            assert (u == v) - K[u].get(v, 0) == sum((lam * vals[u] * vals[v] for _, lam, vals in B if vals[u] and vals[v]))

    def times(X, Y, n, mod=None):
        out = [0] * n
        for i, x in enumerate(X):
            if i >= n:
                break
            for j, y in enumerate(Y[:n - i]):
                out[i + j] += x * y
        return [c % mod for c in out] if mod else out

    # Build (20) as a polynomial matrix before substitution.
    L = []
    for i, (k, v) in enumerate(I):
        u = labels[i]
        row = [[F(0)] * 3 for _ in range(N)]
        for j, (l, w) in enumerate(I):
            z = labels[j]
            kk = K[u].get(z, 0)
            co = [F(kk)]
            for t in range(Q):
                if (z[0] ^ u[1]) >> t & 1:
                    co = times(co, [1, F(-1, t + 1)], 3)
            co[0] += int(u == z) - kk
            for t, c in enumerate(co):
                row[w][t] += c
        assert all((row[w][0] == (w == v) for w in range(N)))
        L.append(row)

    def countpoly(forms, n, active=None, mod=None):
        a = [1]
        for k in range(len(e)):
            if active is not None and k not in active:
                continue
            c = [1]
            for i, (l, v) in enumerate(I):
                if l != k:
                    continue
                h = [-u for u in forms[i]]
                h[0] += 1
                c = times(c, h, n, mod)
            c = [-u for u in c]
            c[0] += 1
            a = times(a, c, n, mod)
        return a

    def red(x):
        return x.numerator * pow(x.denominator, -1, mod) % mod

    # Exhaustively compute H over the rationals.
    H = [0] * (M * 2 + 1)
    for x in range(1 << N):
        forms = [[sum((row[w][j] for w in range(N) if x >> w & 1)) for j in range(3)] for row in L]
        H = [y + z for y, z in zip(H, countpoly(forms, len(H)))]
    HM = [red(x) for x in H]
    assert H[0] == 120 and H[0] % 5 == 0 and any((x.denominator > 1 for x in H))

    def shift(A, t, n):
        return [sum((A[i] * comb(i, k) * t ** (i - k) for i in range(k, len(A)))) % mod for k in range(n)]

    def weight(u, b):
        k = q - u.bit_count()
        return 1 if b == 0 else (-1) ** k * comb(b - 1, k)

    # Group by feasible integer measurement values only.
    jets = {}
    for t in range(1, Q + 1):
        groups = [[w for w in range(N) if a[w] >> (t - 1) & 1 == g] for g in range(2)]
        active = [[k for k in range(len(e)) if d[k] >> (t - 1) & 1 == g] for g in range(2)]
        masks = [sum((1 << w for w in vs)) for vs in groups]
        assert all((len(vs) == 4 for vs in groups))

        def measured(x, g):
            return tuple((sum((vals[labels[i]] for i, (_, v) in enumerate(I) if x >> v & 1)) for _, lam, vals in B))
        mappers = [defaultdict(list) for _ in range(2)]
        for g in range(2):
            for x in range(1 << N):
                if x & ~masks[g] == 0:
                    mappers[g][measured(x, g)].append(x)

        def bases(g, x, mu):
            base = {}
            for i, (k, v) in enumerate(I):
                if k not in active[g]:
                    continue
                u = labels[i]
                ehat = sum((lam * vals[u] * (mu[0][j] + mu[1][j]) for j, (_, lam, vals) in enumerate(B)))
                local = 0
                for j, (_, w) in enumerate(I):
                    z = labels[j]
                    kk = K[u].get(z, 0)
                    if not kk:
                        continue
                    for h in range(1, Q + 1):
                        if (z[0] ^ u[1]) >> (h - 1) & 1:
                            kk *= 1 - F(t, h)
                    if kk:
                        assert w in groups[g]
                        local += kk * (x >> w & 1)
                base[i] = red(ehat + local)
            return base
        base_table = {}
        for mu in product(*mappers):
            for g in range(2):
                for x in mappers[g][mu[g]]:
                    base_table[g, x, mu] = bases(g, x, mu)
        jet = [0] * J
        shifts = [[shift(list(map(red, co)), t, 3) for co in row] for row in L]
        for u in range(1 << N):
            if u.bit_count() > q:
                continue
            deltas = [[0] + [sum((row[w][k] for w in range(N) if u >> w & 1)) % mod for k in [1, 2]] for row in shifts]
            pmap = [{mx: [x for x in xs if u & masks[g] & ~x == 0] for mx, xs in mappers[g].items()} for g in range(2)]
            for mu in product(*[[k for k, v in m.items() if v] for m in pmap]):
                products = [defaultdict(lambda: [0] * J) for _ in range(2)]
                for g in range(2):
                    for x in pmap[g][mu[g]]:
                        base = base_table[g, x, mu]
                        forms = {i: [bc] + deltas[i][1:] for i, bc in base.items()}
                        arr = countpoly(forms, J, active[g], mod)
                        h = x.bit_count()
                        products[g][h] = [(b + c) % mod for b, c in zip(products[g][h], arr)]
                for (h0, p0), (h1, p1) in product(*[list(ps.items()) for ps in products]):
                    coeff = weight(u, h0 + h1 - u.bit_count())
                    jet = [(b + c * coeff) % mod for b, c in zip(jet, times(p0, p1, J, mod))]
        expected = shift(HM, t, J)
        assert jet == expected, (t, jet, expected)
        jets[t] = jet

    # Recover all coefficients via the Hermite formula (14).
    H2 = [0] * (Q * J)
    for t, jet in jets.items():
        G = [1]
        for a2 in jets:
            if a2 != t:
                for _ in range(J):
                    G = times(G, [-a2, 1], len(G) + 1, mod)
        A = shift(G, t, J)
        B2 = []
        for i in range(J):
            B2.append((jet[i] - sum((B2[j] * A[i - j] for j in range(i)))) * pow(A[0], -1, mod) % mod)
        term = times(G, shift(B2, -t, J), Q * J, mod)
        H2 = [(b + c) % mod for b, c in zip(H2, term)]
    assert H2 == HM + [0] * (Q * J - len(HM)), (H2, HM)
    return dict(matrix_entries=len(K) ** 2, exceptional=len(B), jets=jets, H=[str(x) for x in H], constant_term=H2[0], prime=p, modulus=mod, jet_length=J, toy_parameters=dict(r=2, Q=Q, R=R, N=N))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are checked")
    print(json.dumps(dict(placement=check_placement(), support=check_support(),
                          minimality=check_minimality(), rates=rates(), spectral=spectral_example(),
                          scope="Finite checks only. Small spectral example lies outside the tail assumptions."), indent=2))
