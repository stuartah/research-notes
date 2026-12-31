"""Exact finite tests of w <= 2c at c=3. Run with Python 3.10+.
All arithmetic is integral. Fraction-free column elimination computes rational
ranks, and a nonzero null vector is checked directly for every positive test.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd

def subsets(n,d):
    return [sum(1<<i for i in a) for a in combinations(range(n),d)]

def mul(p,q):
    a=Counter()
    for x,u in p.items():
        for y,v in q.items():
            if not x&y:
                a[x|y]+=u*v
    return {x:u for x,u in a.items() if u}

def sub(v,w,p,q):
    # return p*v - q*w
    z={j:x*p for j,x in v.items()}
    for j,x in w.items():
        z[j]=z.get(j,0)-x*q
        if not z[j]: del z[j]
    return z

def kernel(n,polys,d):
    """First nonzero kernel vector, or None if all columns are independent."""
    piv={}
    for x in subsets(n,d):
        col={(i,y|x):a for i,p in enumerate(polys) for y,a in p.items() if not x&y}
        rep={x:1}
        while col:
            k=min(col)
            if k not in piv:
                piv[k]=col,rep
                break
            old,c=piv[k]
            p,q=old[k],col[k]
            g=gcd(p,q)
            p,q=p//g,q//g
            col=sub(col,old,p,q)
            rep=sub(rep,c,p,q)
            if max(abs(p),abs(q))>1:
                g=gcd(*col.values(),*rep.values())
                if g>1:
                    col={j:v//g for j,v in col.items()}
                    rep={j:v//g for j,v in rep.items()}
        else:
            assert rep and all(not mul(f,rep) for f in polys)
            return rep
    return None

def test(n,p):
    powers=[{0:1}]
    while powers[-1]: powers.append(mul(p,powers[-1]))
    r=len(powers)-2
    for c in range(1,4):
        for a in range(c+1):
            h=c-a
            if h>r: continue
            z=kernel(n,[powers[h+1]],a)
            if not z: continue
            if c!=3: return (c,)
            rows=[{e:w for e,w in p.items() if e&(1<<i)} for i in range(n)]
            # Degree six suffices, irrespective of the minimum witness degree.
            w=kernel(n,rows,6)
            assert w, (n,p)
            assert all(e.bit_count()==6 for e in w)
            t=next(d for d in range(n) if any(all(e&x for e in p) for x in subsets(n,d)))
            return (c,r,a,t)
    return (4,) # means cost >= 4

def families():
    n=10
    # Two constant within-class weights and one nonzero crossing weight.
    # The five labelled cut sizes run from 1+9 to 5+5. Count parameters,
    # including assignments that yield isomorphic graphs or identical forms.
    for k in range(1,6):
        for a,b,c in product([-1,0,1],repeat=3):
            if not c: continue
            p={1<<i|1<<j:(a if j<k else b if i>=k else c)
               for i,j in combinations(range(n),2)}
            yield 'cuts',n,{e:w for e,w in p.items() if w}
    # Two 4-cliques, a vertex 8 joined to both, and a leaf 9.
    # Each clique has opposite weights u,v,-u-v. Vary attachments and
    # the two triples of weights independently.
    for a,b in product([(1,1,-2),(1,2,-3)],repeat=2):
        for f,g in product([(1,0,0,0),(1,-1,0,0),(1,2,-1,0),(1,1,1,1),(2,-3,4,1)],repeat=2):
            p={1<<8|1<<9:1}
            for j,weights,links in [(0,a,f),(4,b,g)]:
                for u,v in combinations(range(4),2):
                    p[1<<(j+u)|1<<(j+v)]=weights[(u^v)-1]
                for u,w in enumerate(links):
                    if w: p[1<<8|1<<(j+u)]=w
            yield 'cliques',n,p

def sharp_controls():
    # Three disjoint four-cliques with opposite weights u,v,-u-v.
    # Check that the minimum row degree is exactly six. Degree five
    # suffices to exclude every smaller degree by monomial lifting.
    for trip in product([(1,1,-2),(1,2,-3)],repeat=3):
        p={1<<(i+k)|1<<(j+k):a[(i^j)-1] for k,a in zip((0,4,8),trip)
             for i,j in combinations(range(4),2)}
        assert test(12,p)==(3,6,3,9)
        rows=[{e:w for e,w in p.items() if e&(1<<i)} for i in range(12)]
        assert kernel(12,rows,5) is None
    print("Twelve vertices. All eight disjoint controls have c=3, r=6, t=9 and w=6.")

if __name__=='__main__':
    counts=Counter()
    for label,n,p in families():
        counts[(label,*test(n,p))]+=1
    print('Ten vertices. Counts are labelled parameter choices.')
    print('A lone 4 means cost at least four. For cost three the columns give')
    print('last exponent, first minimizing degree, and graph cover number.')
    for t,v in sorted(counts.items()):print(*t,'=',v)
    print('Tested',sum(counts.values()),'choices. Verified a degree-six row witness in',
          sum(v for t,v in counts.items() if t[1]==3),'cost-three cases.')
    sharp_controls()
