#!/usr/bin/env python3
"""Exact example checks for the note, using only the Python standard library.

A coefficient (a,b) means a+b*w in Z[w]/(1+w+w^2). A monomial is a
frozenset of vertices. Enumerate joint covers directly. For each graph,
find a permutation sending each vertex to a neighbor. Putting half a unit
on each of its directed arcs saturates every vertex and attains |V|/2.
"""
from itertools import combinations
from fractions import Fraction

ONE, NEG, W, W2 = (1, 0), (-1, 0), (0, 1), (-1, -1)


def add(*polys):
    out = {}
    for poly in polys:
        for k, (a, b) in poly.items():
            c, d = out.get(k, (0, 0))
            out[k] = a+c, b+d
    return {k: v for k, v in out.items() if v != (0, 0)}


def neg(p):
    return {k: (-a, -b) for k, (a, b) in p.items()}


def mul(p, q):
    return add(*({i | j: (a*c-b*d, a*d+b*c-b*d)}
                 for i, (a, b) in p.items()
                 for j, (c, d) in q.items() if i.isdisjoint(j)))


def equal_weights(sets):
    return {frozenset(s): ONE for s in sets}


def four(start, weights):
    """Weights on the three matchings, in order 01|23, 02|13, 03|12."""
    pairs = list(combinations(range(start, start+4), 2))
    return {frozenset(pair): value for pair, value in
            zip(pairs, weights + weights[::-1]) if value != (0, 0)}


def five(start):
    star = equal_weights((start, j) for j in range(start+1, start+5))
    return add(star, four(start+1, [ONE, W, W2]))


def cover(edges):
    vertices = sorted(set().union(*edges))
    for size in range(len(vertices)+1):
        for s in combinations(vertices, size):
            if all(not e.isdisjoint(s) for e in edges):
                return size
    raise ArithmeticError("no cover")


def fractional(edges):
    if any(len(e) != 2 for e in edges):
        raise ValueError("graph expected")
    v = sorted(set().union(*edges))

    def search(i, used):
        if i == len(v):
            return True
        return any(search(i+1, used | {j}) for j in v
                   if j not in used and frozenset((v[i], j)) in edges)

    if not search(0, set()):
        raise ArithmeticError("no saturating permutation")
    return Fraction(len(v), 2)


def check(name, p, q, tau, size=None, edge_count=None):
    if not p or not q or mul(p, q):
        raise ArithmeticError(name + ": factors or product")
    supports = set(p) | set(q)
    if cover(supports) != tau:
        raise ArithmeticError(name + ": transversal")
    line = f"{name}: product zero, cover {tau}"
    if size is not None:
        if len(supports) != edge_count or fractional(supports) != size:
            raise ArithmeticError(name + ": support or fractional matching")
        line += f", edges {edge_count}, fractional matching {size}"
    print(line)


def main():
    weights = [ONE, ONE, (-2, 0)]
    internal = add(four(0, weights), four(4, weights))
    cross = equal_weights((i, j) for i in range(4) for j in range(4, 8))
    check("Pouzet K8", internal, cross, 7, 4, 28)
    d, e = five(0), five(5)
    check("One block", d, d, 4, Fraction(5, 2), 10)
    cycle = four(5, [ONE, ONE, (0, 0)])
    cycle[frozenset((5, 7))] = NEG
    missing = add(cycle, equal_weights([(5, 8)]))
    complete = four(5, [ONE, ONE, ONE])
    complete[frozenset((5, 8))] = (-2, 0)
    for name, other, tau, value, count in (
            ("Two disjoint blocks", e, 8, 5, 20),
            ("Two intersecting blocks", five(4), 7, Fraction(9, 2), 20),
            ("Block plus cycle", cycle, 6, Fraction(9, 2), 14),
            ("Block plus K4 minus an edge", missing, 6, Fraction(9, 2), 15),
            ("Block plus K4", complete, 7, Fraction(9, 2), 16)):
        if mul(other, other):
            raise ArithmeticError(name + ": second square")
        check(name, add(d, other), add(d, neg(other)), tau, value, count)

    r = four(10, [ONE, W, W2])
    s = equal_weights((i,) for i in range(10, 14))
    if mul(r, r) or mul(r, s) or cover(set(r)) != 3:
        raise ArithmeticError("four-vertex annihilator")
    p, q = add(d, e, r), mul(add(d, neg(e)), s)
    if cover(set(p)) != 11 or any(len(t) != 3 for t in q):
        raise ArithmeticError("quadratic and cubic")
    check("Pairs and triples", p, q, 11)


if __name__ == "__main__":
    main()
