"""Enumerate the row-lemma tests on n=5. No packages required."""
from itertools import combinations
from math import comb
def mask(t):
    return sum(1<<i for i in t)
def subsets(n,k):
    return [mask(t) for t in combinations(range(n),k)]
def full_column_rank(columns,prime=101):
    """Sparse column elimination. A successful test also proves full rank over Q."""
    pivots={}
    for col in columns:
        v=dict(col)
        while v:
            k=min(v)
            if k not in pivots:
                inv=pow(v[k],-1,prime)
                pivots[k]={j:(inv*a)%prime for j,a in v.items()}
                break
            a=v[k]
            for j,b in pivots[k].items():
                c=(v.get(j,0)-a*b)%prime
                if c:
                    v[j]=c
                elif j in v:
                    del v[j]
        else:
            return False
    return True
n=5
single=subsets(n,1)
edges=subsets(n,2)
tested=nontrivial=0
for graph in range(1<<len(edges)):
    E=[e for j,e in enumerate(edges) if graph>>j&1]
    for m in (1,2):
        terms=subsets(n,m)
        covers=[c for c in subsets(n,2*m) if all(c&e for e in E)]
        base={}
        for t in terms:
            base[t]={(i,t|e):1 for e in E if not t&e for i in single if i&e}
        for U in range(1<<n):
            tested+=1
            # U=0 tests the unmarked assertion. Otherwise the marked annihilator
            # is the sum of the variables in U. Bad terms fit no permitted cover.
            bad=[t for t in terms if not any((U|t)&~c==0 for c in covers)]
            if bad:
                nontrivial+=1
                cols=[{**base[t],**{(0,t|i):1 for i in single if i&U and not i&t}}
                      for t in bad]
                assert full_column_rank(cols),(graph,m,U,bad)
print("Row bound on all simple graphs on five labelled points, edge weights 1.")
print(tested,"graph/degree/mark cases,",nontrivial,"nonempty bad column sets.")
print("Every bad column set has full rank mod 101, hence over Q.")

