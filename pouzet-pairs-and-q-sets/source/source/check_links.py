"""Exact checks of the new small-degree calculations. Python 3 and SymPy."""
from itertools import combinations as choose, combinations_with_replacement as multi
import sympy as S

def table():
    ans={}
    for q in (3,4,5):
        target=5*q-3
        for d in range(1,q):
            s=q-d
            for r in range(q+1,q+d+1):
                for k in range(d,2*r+1):
                    upper=min(4*r-1,s-1+4*r-k,s+k+max(4*s,s+q+1))
                    if upper < target:
                        continue
                    if s==1 and k<min(5*q-8,4*q-5):
                        continue
                    ans.setdefault((q,d,s,r),[]).append(k)
    assert ans=={(3,2,1,5):[7,8], (4,3,1,7):[11], (4,2,2,6):[7,8],
                 (3,1,2,4):[2,3,4,5], (4,1,3,5):[2,3,4,5],
                 (5,2,3,7):[7,8], (5,1,4,6):[2,3,4,5]}
    print('q,d,s,r -> k',sorted(ans.items()))

def component():
    keep=[]
    for a in range(1,4):
        for d in range(1,a+1):
            u=a-d
            for r in range(5,5+d):
                for k in range(d,2*r+1):
                    if min(u+k+4*(4-d),4*r-k+max(0,u-1))>=17:
                        keep.append((a,d,u,r,k))
    assert keep==[(3,1,2,5,3),(3,1,2,5,4)]
    assert [v for v in keep if v[-1]-1+v[2]+12>=17]==[(3,1,2,5,4)]
    print('c=4, graph cost at least 17 before one-point retention', keep)
    for c in range(1,101):
        for h in range(c+1):
            for b in range(c-h+1):
                assert 3*c+1-b-(b+h)>=c+1
    print('Row count for the exchange through c=100 passed.')

def mixed():
    mon=[e for e in multi(range(4),3) if len(set(e))>=2]
    rows=[]
    for tri in choose(range(4),3):
        for i in range(4):
            row=[0]*len(mon)
            for pair in choose(tri,2):
                row[mon.index(tuple(sorted(pair+(i,))))]+=1
            rows.append(row)
    rank=S.Matrix(rows).rank()
    assert len(mon)==rank==16
    print('Mixed row identities, rank',rank,'of',len(mon))
    pairs=list(choose(range(5),2))
    M=S.Matrix([[int(set(e)<=set(t)) for e in pairs] for t in choose(range(5),3)])
    assert M.rank()==10
    print('Five-point inclusion determinant',M.det())

def coefficients():
    # Keep internal monomials squarefree, with formal exterior coefficients.
    h=S.symbols("h0:5")
    D=S.symbols("D")
    a={ij:S.Symbol("a%d%d"%ij) for ij in choose(range(5),2)}
    terms={0:D}
    for i in range(5):terms[1<<i]=h[i]
    for (i,j),v in a.items(): terms[(1<<i)|(1<<j)]=v
    for s in [2,3,4]:
        poly={0:1}
        for _ in range(s+1):
            new={}
            for u,x in poly.items():
                for v,y in terms.items():
                    if u&v==0 and (u|v).bit_count()<=3:
                        new[u|v]=new.get(u|v,0)+x*y
            poly=new
        for i,j,k in choose(range(5),3):
            T=(1<<i)|(1<<j)|(1<<k)
            E=((s-1)*h[i]*h[j]*h[k]*D**(s-2)
                +(a[i,j]*h[k]+a[i,k]*h[j]+a[j,k]*h[i])*D**(s-1))
            assert S.expand(poly[T]-s*(s+1)*E)==0
        print('s =',s,'all 10 unrestricted triple coefficients passed.')
    for n in [4,5]:
        assert (S.ones(n)-S.eye(n)).det()==(-1)**(n-1)*(n-1)
    print("Complementary-index systems in orders 4 and 5 invertible.")

def wings():
    for A,B in [(set(range(4)),set(range(4,8))), (set(range(5)),set(range(4,8)))]:
        terms=[set(a+b) for a in choose(A,2) for b in choose(B,2) if len(set(a+b))==4]
        assert len(terms)==len(set(map(frozenset,terms)))
        for k in (2,3):
            covers=[set(T) for T in choose(range(8),k) if all(set(T)&t for t in terms)]
            expect=[set(T) for X in (A,B) if len(X)==4 for T in choose(X,3)] if k==3 else []
            assert set(map(frozenset,covers))==set(map(frozenset,expect))
        print('Wing sizes',len(A),len(B),'terms',len(terms),'three-point covers',len(covers))
table()
component()
mixed()
coefficients()
wings()
