#!/usr/bin/env python3
"""Check the linear equation in the nine-vertex obstruction.

Run with Python 3.8 or newer. Only the standard library is needed.

For each listed prime p, form the linear map
    (U, V) -> ell U + m V
from pairs of squarefree quadratics on eight variables to squarefree
cubics. Products take place modulo the squares of the variables. Each
coefficient pair (ell_i, m_i) is nonzero. Test every direction pattern
with at most four occurrences of any one direction, allowing the 4+4
pattern handled separately in the proof.

The predicted nullity is eight plus two per class of size four. The eight
parameters come from (m H, -ell H), with H linear. Each exceptional class
gives a two-dimensional space of quadratics on the complementary four
positions annihilated by the corresponding linear form.

The calculation tests the linear equation over three prime fields.
It does not test the nonlinear equation or replace the general proof.
"""

from collections import Counter
from itertools import combinations, permutations


PRIMES = (5, 7, 11)
VERTICES = tuple(range(8))
PAIRS = tuple(combinations(VERTICES, 2))
PAIR_INDEX = {pair: i for i, pair in enumerate(PAIRS)}
TRIPLES = tuple(combinations(VERTICES, 3))


def partitions(total, largest=4):
    """Generate nonincreasing multiplicity lists, with each part at most four."""
    if total == 0:
        yield ()
        return
    for size in range(min(total, largest), 0, -1):
        for tail in partitions(total - size, size):
            yield (size,) + tail


def representatives(pattern, prime):
    """Return direction lists sufficient to cover every possible rank.

    Variable permutations and nonzero scalings preserve rank. So does an
    invertible change of basis of the two linear forms, by the inverse
    change of multipliers. The projective line permits any ordered triple
    of distinct directions to be sent to infinity, zero and one. Assign
    these to the three largest classes, or use just infinity and zero if
    there are two classes. Sort the labels of tied remaining classes.
    """
    if len(pattern) > prime + 1:
        return
    for tail in permutations(range(2, prime), max(0, len(pattern) - 3)):
        if any(pattern[3 + i] == pattern[4 + i] and tail[i] > tail[i + 1]
               for i in range(len(tail) - 1)):
            continue
        points = ((1, 0), (0, 1), (1, 1)) + tuple((t, 1) for t in tail)
        yield tuple(point for point, count in zip(points, pattern)
                    for _ in range(count))


def matrix_rows(points):
    """The entry for a pair in a triple uses its complementary vertex."""
    for triple in TRIPLES:
        row = {}
        for vertex in triple:
            pair = tuple(i for i in triple if i != vertex)
            column = PAIR_INDEX[pair]
            ell_i, m_i = points[vertex]
            if ell_i:
                row[column] = ell_i
            if m_i:
                row[len(PAIRS) + column] = m_i
        yield row


def rank_mod_prime(rows, prime):
    """Sparse row reduction with pivots normalized to one in the prime field."""
    pivots = {}
    for row in rows:
        while row:
            lead = min(row)
            scale = row[lead]
            if lead not in pivots:
                inverse = pow(scale, -1, prime)
                pivots[lead] = {j: x * inverse % prime for j, x in row.items()}
                break
            for j, x in pivots[lead].items():
                value = (row.get(j, 0) - scale * x) % prime
                if value:
                    row[j] = value
                else:
                    row.pop(j, None)
    return len(pivots)


def check(prime):
    patterns = 0
    counts = Counter()
    for pattern in partitions(len(VERTICES)):
        if len(pattern) > prime + 1:
            continue
        patterns += 1
        expected = 8 + 2 * pattern.count(4)
        for points in representatives(pattern, prime):
            rank = rank_mod_prime(matrix_rows(points), prime)
            nullity = 2 * len(PAIRS) - rank
            if nullity != expected:
                raise ArithmeticError(
                    f"p={prime}, pattern={pattern}, points={points}, "
                    f"nullity={nullity}, expected={expected}"
                )
            counts[nullity] += 1
    return patterns, counts


def main():
    print("prime  patterns  lists  nullity_8  nullity_10  nullity_12")
    total = 0
    for prime in PRIMES:
        patterns, counts = check(prime)
        lists = sum(counts.values())
        total += lists
        print(f"{prime:5}  {patterns:8}  {lists:5}  "
              f"{counts[8]:9}  {counts[10]:10}  {counts[12]:10}")
    print(f"All {total} direction lists have the predicted nullity.")


if __name__ == "__main__":
    main()
