"""Independent checks of the matching example and the strict crossing estimate."""
from math import comb, factorial
from itertools import combinations
from random import Random

def subsets(n,k):
    return [sum(1<<i for i in T) for T in combinations(range(n),k)]

# Use the integral coefficients q! * (-1)^j / binomial(q,j).
def side(q):
    qsets=subsets(2*q,q)
    weights={}
    distinguished=(1<<q)-1
    for t in qsets:
        j=(t&distinguished).bit_count()
        weights[t]=((-1)**j)*factorial(j)*factorial(q-j)
    assert len(weights)==comb(2*q,q) and all(weights.values())
    for w in subsets(2*q,q+1):
        assert sum(weights[w^(1<<i)] for i in range(2*q) if w&(1<<i))==0
    return list(weights)

def cover(q,terms):
    # Brute-force all vertex subsets, using the two side masks.
    size=2*q
    good=[min(all(t&mask for t in terms),1) for mask in range(1<<size)]
    full=(1<<size)-1
    costs=[A.bit_count()+B.bit_count() for A in range(1<<size)
           for B in range(1<<size) if (A==full or B==full) and good[A] and good[B]]
    assert min(costs)==3*q+1

def injective(matrix,p=1009):
    # C times a mixed quadratic, in bidegree (2,2).
    # A full column rank reduction mod p suffices over the rationals.
    n=len(matrix)
    pivots={}
    for i,k in combinations(range(n),2):
        for j,l in combinations(range(n),2):
            row={i*n+j:matrix[k][l],i*n+l:matrix[k][j],
                 k*n+j:matrix[i][l],k*n+l:matrix[i][j]}
            row={t:u%p for t,u in row.items() if u%p}
            while row:
                col=min(row)
                if col not in pivots:
                    inv=pow(row[col],-1,p)
                    pivots[col]={t:(u*inv)%p for t,u in row.items()}
                    break
                f=row[col]
                for t,u in pivots[col].items():
                    v=(row.get(t,0)-f*u)%p
                    if v: row[t]=v
                    else: row.pop(t,None)
            if len(pivots)==n*n: return True
    return False

if __name__=='__main__':
    for q in range(1,10):
        terms=side(q)
        if q<=4: cover(q,terms)
    print("Full support and zero product over the integers, q = 1 to 9.")
    print("Minimum joint cover by exhaustive enumeration, q = 1 to 4: 4, 7, 10, 13.")
    rng=Random(20261230)
    for i in range(256):
        M=[[1 if j==k else rng.choice([-1,0,1]) for j in range(6)] for k in range(6)]
        assert injective(M)
    print("Strict cut bound at q = 2, bidegree (1,1): 256 matched 6 by 6 examples of full column rank.")
