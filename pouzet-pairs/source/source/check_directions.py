#!/usr/bin/env python3
"""Test the distinguished position in Lemma 5 without any maximality rule.

Normalize position 1 to infinity. The remaining seven positions constitute
a multiset on the projective line. Enumerate every such multiset in F5
and F7 with no multiplicity greater than three. Reuse the matrix and
elimination routines of check_pencil.py. Only the Python library is needed.
"""
from collections import Counter
from itertools import combinations_with_replacement
from check_pencil import PAIRS, matrix_rows, rank_mod_prime


def run(p):
    infinity = (1, 0)
    points = [infinity] + [(t, 1) for t in range(p)]
    counts = Counter()
    for tail in combinations_with_replacement(points, 7):
        c = Counter(tail)
        if max(c.values()) > 3:
            continue
        directions = (infinity,) + tail
        # m has at least four active positions, so H -> mH is injective.
        # With exactly four, the extra W has two free parameters.
        dim = 2 * len(PAIRS) - rank_mod_prime(matrix_rows(directions), p)
        expected = 10 if c[infinity] == 3 else 8
        if dim != expected:
            raise ArithmeticError((p, directions, dim, expected))
        counts["maximum" if c[infinity]+1 >= max(c.values()) else "other"] += 1
        counts[dim] += 1
    print(f"{p:5}  {counts['maximum']:7}  {counts['other']:8}  "
          f"{counts[8]:9}  {counts[10]:10}  {counts[8]+counts[10]:5}")


if __name__ == "__main__":
    print("prime  maximum  nonmax  " + "  nullity_8  nullity_10  total")
    for prime in (5, 7):
        run(prime)
