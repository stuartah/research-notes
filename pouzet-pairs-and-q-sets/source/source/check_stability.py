"""Finite checks of the two omissions, the stability recurrence and the dimension count."""
from itertools import combinations
from math import comb
# Compare both sides of inclusion-exclusion before applying the
# zero-superset-sum relations. By permutation symmetry fix A.
n=0
for v in range(1,15):
    for u in range(v//2+1):
        A=set(range(u))
        for B in combinations(range(v),u):
            j=len(A.intersection(B))
            assert (j==0)==sum((-1)**t*comb(j,t) for t in range(j+1))
            if j==u:assert set(B)==A
            n+=1
print("Disjoint omission identity through layer size 14:",n,"coefficient tests.")
f=lambda z:2*z*z-z
count=0
for delta in range(81):
    for a in range(delta+1):
        assert f(a)+f(delta-a)<=f(delta)
        for d in range(1,delta-a+1):
            for p in range((delta-a-d)//2+1):
                assert a+d<=delta
                assert 1-d+2*p+f(a)+4*a<=f(delta)
                count+=1
print("Stability recurrence through deficit 80:",count,"admissible tuples.")
for n in range(6,10):
    assert 8*comb(n,8)<comb(n,6)
print("Row kernel at order 9: at most",8*comb(9,8),"constraints on",comb(9,6),"coordinates.")
