"""Exact small checks for Theorems 20, 27 and Proposition 32.

Terms are bit masks with rational coefficients. For Proposition 32 we use
the arithmetic in check_examples over the Eisenstein integers instead.
"""
from itertools import combinations
from collections import Counter
from sympy import SparseMatrix
import check_examples as E


def subsets(n,k):
    return [sum(1<<i for i in x) for x in combinations(range(n),k)]


def product(f,g):
    out=Counter()
    for i,a in f.items():
        for j,b in g.items():
            if not i&j:
                out[i|j]+=a*b
    return {i:a for i,a in out.items() if a}


def power(f,k):
    out={0:1}
    for _ in range(k):
        out=product(out,f)
    return out


def kernel(n,p,a):
    """Basis of forms of degree a killed by p."""
    terms=subsets(n,a)
    rows={}
    entries={}
    for j,t in enumerate(terms):
        for e,w in p.items():
            if not t&e:
                i=rows.setdefault(t|e,len(rows))
                entries[i,j]=w
    matrix=SparseMatrix(len(rows),len(terms),entries)
    for v in matrix.nullspace():
        z={terms[j]:v[j] for j in range(len(terms)) if v[j]}
        assert z and not product(p,z)
        yield z


def check_lift(n,p):
    for c in range(1,n+1):
        tests=Counter()
        for a in range(c+1):
            h=c-a
            terms=set()
            for z in kernel(n,power(p,h+1),a):
                terms.update(z)
            for t in terms:
                d={e:w for e,w in p.items() if not e&t}
                assert not power(d,c+1)
                l=max(i for i in range(c+1) if power(d,i))
                witness=product({t:1},power(d,l))
                assert witness and a+2*l<=2*c+a<=3*c
                for j in range(n):
                    row={e:w for e,w in p.items() if e&(1<<j)}
                    assert not product(row,witness)
                tests[a]+=1
        if tests:
            print("Theorem 20. Cost",c,"terms checked by starting degree",dict(tests))
            return c
    raise AssertionError("no minimizing witness")


def minimum_covers(n,g):
    for k in range(n+1):
        covers=[x for x in subsets(n,k) if all(x&e for e in g)]
        if covers:
            return covers


def components(m,g,c,q,isolates):
    """Two equal components. Use all minimum covers of the first.

    For every vector of a kernel basis test each extracted coefficient.
    The union over a basis contains every term of any partner Q.
    """
    n=2*m+isolates
    other={e<<m:w for e,w in g.items()}
    p=g|other
    assert check_lift(m,g)==c and q>=2*c
    basis=list(kernel(n,p,q))
    assert basis
    first=(1<<m)-1
    extractions=0
    empty=0
    missed=set()
    tests=0
    for x in minimum_covers(m,g):
        choices=[t for t in subsets(m,c) if not t&x]
        for z in basis:
            surviving={i:w for i,w in z.items() if not i&x}
            assert not product(other,surviving)
            union=set()
            for t in choices:
                reduced={i^t:w for i,w in surviving.items() if t&i==t}
                assert not product(other,reduced)
                assert all(i.bit_count()==q-c for i in reduced)
                extractions+=bool(reduced)
                union.update(reduced)
            empty+=not union
            for term in surviving:
                if any((term&e)==e for e in other):
                    continue
                u=term&first
                outside=term^u
                coeff={i&first:w for i,w in z.items() if i&~first==outside}
                assert coeff and not product(g,coeff)
                assert u.bit_count()>=c
                assert any((term&v)==v for v in union)
                missed.add(u.bit_count())
            # Every residual cover also meets every surviving term.
            for y in range(1<<n):
                if y&x or any(not e&y for e in other) or any(not a&y for a in union):
                    continue
                assert all(i&y for i in surviving)
                tests+=1
    print("Theorem 27. (c,q,n) =", (c,q,n), "basis size",len(basis),
          "nonzero extractions",extractions,"families with empty support",empty,
          "internal sizes on edge-free exteriors",sorted(missed),"cover tests",tests)
    assert extractions and empty and tests and missed


def four_point_test():
    d0=E.four(0,[E.ONE,E.W,E.W2])
    l=E.equal_weights((j,) for j in range(4))
    xy=E.equal_weights([(4,5)])
    pair=E.equal_weights([(4,),(5,)])
    assert not E.mul(d0,d0) and not E.mul(l,d0)
    for k in (l,E.neg(l)):
        for edge in (xy,E.neg(xy)):
            d=E.add(d0,E.mul(pair,k),edge)
            square=E.mul(d,d)
            term=E.add(E.mul(edge,d0),E.mul(xy,E.mul(k,k)))
            assert square==E.add(term,term) and not E.mul(pair,square)
            right=E.mul(xy,E.mul(l,E.mul(k,k)))
            assert right and E.mul(E.add(l,pair),square)==E.add(right,right)
    print("Proposition 32. All four signed extensions gave the nonzero cubic term.")


if __name__=="__main__":
    star={3:1,5:-2,9:3}
    bipartite={5:1,9:2,17:3,6:1,10:-1,18:2}
    components(4,star,1,3,1)
    components(5,bipartite,2,4,0)
    components(5,bipartite,2,5,0)
    check_lift(7,{3:1,12:2,48:-3,96:1})
    four_point_test()
