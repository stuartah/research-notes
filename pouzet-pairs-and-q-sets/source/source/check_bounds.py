"""Finite checks of the numerical estimates. These do not prove the bounds."""
from check_examples import ONE, W, W2, four, five, add, neg, mul, equal_weights
from itertools import combinations

def costs(q):
    # Only s>0 and r>q need optimization. The decreasing and increasing
    # affine bounds have their maximum minimum at the crossing or an endpoint.
    limit = 24*q//5-1
    tested = 0
    high = 4*q
    for j in range(1,q):
        r=q+j
        for d in range(j,q):
            s=q-d
            b=4*r+s-1
            a=s+max(4*s,s+q+1)
            near={max(d,min(2*r,(b-a)//2+z)) for z in [0,1]}|{d,2*r}
            for k in near:
                v=min(4*r-1,b-k,a+k)
                assert v<=limit,(q,r,d,k,v,limit)
                high=max(high,v)
                tested+=1
            if q>=4:
                # Every candidate surviving the threshold must be in this interval.
                lo=max(d,5*q-2-a)
                hi=min(2*r,b-(5*q-2))
                if lo<=hi and 4*r-1>=5*q-2:
                    assert d==j==1 and lo>=3 and hi<=4
    return tested,high

def examples():
    # P is a sum of square-zero blocks. Verify PQ=0 by direct multiplication,
    # including the alternative odd construction with a square-zero K4.
    for q in range(2,7):
        D=[five(i*5) for i in range(q-q%2)]
        Q={frozenset(): ONE}
        for i in range(0,len(D),2):
            Q=mul(Q,add(D[i],neg(D[i+1])))
        if q%2:
            n=5*len(D)
            D.append(four(n,[ONE,W,W2]))
            Q=mul(Q,equal_weights([(v,) for v in range(n,n+4)]))
        P=add(*D)
        assert all(not mul(B,B) for B in D)
        assert Q and all(len(T)==q for T in Q) and not mul(P,Q)
        sets=[set().union(*B) for B in D]
        assert all(set(map(frozenset,combinations(A,2)))==B.keys()
                   for A,B in zip(sets,D))
        assert sum(len(A)-1 for A in sets)==4*q-q%2
        assert all(A.isdisjoint(B) for A,B in combinations(sets,2))
        assert all(any(len(A & T)>=2 for A in sets) for T in Q)
        print('q =',q,'   terms of Q =',len(Q),'   joint cost =',4*q-q%2)
examples()
total=0
for q in range(3,151):
    tested,high=costs(q)
    total+=tested
    if q<=10:
        print('q =',q,'   maximum before small-degree refinements =',high)
print('Endpoints and neighboring integers at the crossing through q = 150:', total)
