"""Small exact tests for rotating singleton exposures and determinant budgets."""
from fractions import Fraction as F
from itertools import product
from random import Random
import json

def rank(A):
    basis = {}
    for row in A:
        x = list(map(F, row))
        for j in range(len(x)):
            if x[j]:
                if j not in basis:
                    basis[j] = [z/x[j] for z in x]
                    break
                x = [a-x[j]*b for a,b in zip(x,basis[j])]
    return len(basis)

rng = Random(1616)
Q,N = 4,4
minors = masks = positive = 0
for case in range(64):
    src = [[rng.randrange(2) for _ in range(Q)] for _ in range(N)]
    dst = [[rng.randrange(2) for _ in range(Q)] for _ in range(2*N)]
    exposed = [(t+case)%N for t in range(Q)]
    # Each variable has two potential output rows. At zero each
    # is its unit vector. Row degree and exposed column can vary.
    slopes = [[rng.choice((-1,0,1)) if i<=case%5 else 0 for j in range(N)]
              for i in range(2*N)]
    deg = [int(any(row)) for row in slopes]
    P = [[[int(i%N==j)+(t+1)*slopes[i][j] for j in range(N)]
          for i in range(2*N)] for t in range(Q)]
    # For two groups the minimum completion rank equals the larger
    # off-diagonal rank, as both can factor through a common space.
    K = [max(rank([[P[t][i][j] for j in range(N)
                  if src[j][t]==g and j!=exposed[t]]
                  for i in range(2*N) if dst[i][t]!=g]) for g in range(2))
         for t in range(Q)]
    # Dual calculations of the strongest margin for this fixed k.
    best = 0
    for f in product(range(3),repeat=N):
        U = [i for i in range(N) if f[i]]
        def row(i): return i+(f[i]-1)*N
        excess = 0
        nulls = 0
        for t in range(Q):
            a = [sum(i!=exposed[t] and src[i][t]==g for i in U) for g in range(2)]
            b = [sum(dst[row(i)][t]==g for i in U) for g in range(2)]
            E = sum(max(0,x-y) for x,y in zip(a,b))
            nu = len(U)-rank([[P[t][row(i)][j] for j in U] for i in U])
            assert E<=K[t]+nu
            nulls+=nu
            excess+=max(E-K[t],0)
        positive+=int(excess>0)
        budget = sum(deg[row(i)] for i in U)
        assert excess<=nulls<=budget
        best=max(best,excess-budget)
        minors+=1
    # Artificially lower the ranks to exercise a positive margin
    # in the mask maximization. Compare with all choices of U,f.
    for ranks in (K,[0]*Q):
        best = 0
        for f in product(range(3),repeat=N):
            U = [i for i in range(N) if f[i]]
            def row(i):return i+(f[i]-1)*N
            value = -sum(deg[row(i)] for i in U)
            for t in range(Q):
                E = sum(max(0,sum(int(i!=exposed[t] and src[i][t]==g)
                           -int(dst[row(i)][t]==g) for i in U)) for g in range(2))
                value+=max(0,E-ranks[t])
            best=max(best,value)
        dual = 0
        for A in product(range(4),repeat=Q):
            value = -sum(ranks[t] for t in range(Q) if A[t])
            for i in range(N):
                z = sum(int(i!=exposed[t])*(A[t]>>src[i][t]&1) for t in range(Q))
                value+=max(0,max(z-deg[a]-sum(A[t]>>dst[a][t]&1 for t in range(Q))
                                 for a in (i,i+N)))
            dual=max(dual,value)
            masks+=1
        assert dual==best
assert positive
print(json.dumps(dict(minors=minors,masks=masks,positive_excess=positive)))
