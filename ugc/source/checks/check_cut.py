"""Exact KKMO checks for left degrees one and three, with parallel edges."""
from itertools import product
from fractions import Fraction as F
import json

X=list(product((-1,1), repeat=2))
edges=[[(0,0)],[(0,1),(1,0),(1,1)]]
perms=[(0,1),(1,0)]
def run():
    pairs=0
    decoders=0
    for fs in product(product((-1,1),repeat=4),repeat=2):
        def f(w,x): return fs[w][X.index(x)]
        def read(e,x):
            w,p=e
            return f(w,tuple(x[i] for i in perms[p]))
        # squared singleton Fourier coefficients give degree-one influences
        I=[[F(sum(f(w,x)*x[j] for x in X),4)**2 for j in range(2)] for w in range(2)]
        assert all(sum(row)<=1 for row in I)
        for E in edges:
            d=len(E)
            g={x:F(sum(read(e,x) for e in E),d) for x in X}
            for j in range(2):
                influence=(sum(g[x]*x[j] for x in X)/4)**2
                assert influence<=sum(I[w][perms[p][j]] for w,p in E)/d
                decoders+=1
            for c in (F(3,4),F(7,8)):
                direct=stability=F(0)
                for x,y in product(X,repeat=2):
                    h=sum(a!=b for a,b in zip(x,y))
                    weight=c**h*(1-c)**(2-h)/4
                    direct+=weight*sum(read(e,x)!=read(t,y) for e,t in product(E,repeat=2))/d**2
                    stability+=weight*g[x]*g[y]
                assert direct==(1-stability)/2
                pairs+=1
    for left,right in product(product(range(2),repeat=2),repeat=2):
        good=[[right[w]==perms[p][left[v]] for w,p in E] for v,E in enumerate(edges)]
        eta=1-F(sum(map(sum,good)),4)
        both=sum(F(sum(row)**2,4*len(row)) for row in good)
        assert both>=1-2*eta
    return dict(cut_tables=256,conditional_stabilities=pairs,influence_checks=decoders,labelings=16)
if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    print(json.dumps(run(),indent=2))
