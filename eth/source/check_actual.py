"""Small exact tests of the post-substitution principal-minor argument."""
from fractions import Fraction as F
from itertools import product
from random import Random
import json

def rank(A):
    basis={}
    for row in A:
        x=list(map(F,row))
        for j in range(len(x)):
            y=x[j]
            if y:
                if j not in basis:
                    basis[j]=[z/y for z in x]
                    break
                x=[a-y*b for a,b in zip(x,basis[j])]
    return len(basis)

rng=Random(2912)
count=singular=inactive=0
N,Q=5,3
for case in range(80):
    keep=list(range(N-case%3))
    src=[[rng.randrange(2) for t in range(Q)] for i in range(N)]
    target=[[rng.randrange(2) for t in range(Q)] for a in range(2*N)]
    def mismatch(a):
        return sum(x!=y for x,y in zip(src[a%N],target[a]))
    rows=[max((i,i+N),key=mismatch) for i in keep]
    d=[rng.randrange(3) for a in target]
    # Constant term identifies both occurrences of a variable.
    C=[[[rng.choice([-1,0,0,1]) if j<=case%N and l<=d[a] else 0
         for j in range(N)] for l in (1,2)] for a in range(2*N)]
    d=[max([0]+[l+1 for l,row in enumerate(A) if any(row)]) for A in C]
    off=[j for j in keep if not any(A[l][j] for A in C for l in range(2))]
    matrices=[]
    K=[]
    for t in range(Q):
        A=[[int(a%N==j)+(t+1)*C[a][0][j]+(t+1)**2*C[a][1][j]
            for j in keep] for a in range(2*N)]
        matrices.append(A)
        # For two groups the exact completion rank is the larger
        # of the two opposite-block ranks, by padding factorizations.
        K.append(max(rank([[A[a][j] for j in keep if src[j][t]==g]
                      for a in range(2*N) if target[a][t]!=g]) for g in range(2)))
        z=sum(src[i][t]!=target[rows[i]][t] for i in off)
        inactive+=z
        assert z<=2*K[-1]
    for col in product(range(4),repeat=Q):
        def red(word,t):return col[t]>>word[t]&1
        E=[[red(src[i],t)-red(target[rows[i]],t) for t in range(Q)] for i in keep]
        U=[i for i in keep if sum(E[i])>0]
        null=[len(U)-rank([[A[rows[i]][j] for j in U] for i in U]) for A in matrices]
        assert sum(null)<=sum(d[rows[i]] for i in U)
        assert all(sum(E[i][t] for i in U)<=null[t]+K[t] for t in range(Q))
        singular+=int(any(null))
        count+=1
assert inactive and singular
print(json.dumps(dict(colorings=count,singular=singular,inactive_foreign=inactive)))
