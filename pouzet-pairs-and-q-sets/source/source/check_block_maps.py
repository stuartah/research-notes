"""Small certificates for the block calculations in Sections 4 and 12.
Run with assertions enabled. Only standard Python is required.
"""
from itertools import combinations
from math import comb
from check_examples import ONE, W, W2, five, mul, add, neg, equal_weights

def rank_mod_7(columns):
    """An independent minor modulo 7 also certifies independence over Q(omega)."""
    pivots={}
    for col in columns:
        v={i:c%7 for i,c in col.items() if c%7}
        while v:
            i=min(v)
            if i not in pivots:
                pivots[i]={j:x*pow(v[i],-1,7)%7 for j,x in v.items()}
                break
            a=v[i]
            for j,x in pivots[i].items():
                b=(v.get(j,0)-a*x)%7
                if b: v[j]=b
                else: v.pop(j,None)
    return len(pivots)

def image(rows,n,d,root):
    assert (root**2+root+1)%7==0
    for a in combinations(range(n),d):
        S=frozenset(a)
        yield {(i,tuple(sorted(S|T))):u+root*v for i,p in enumerate(rows)
               for T,(u,v) in p.items() if not T&S}

def check():
    A,B=five(0),five(5)
    D=add(A,B)
    H=add(A,neg(B))
    rows=[{e:w for e,w in A.items() if i in e} for i in range(5)]
    assert not mul(D,H) and all(not mul(row,A) for row in rows)
    cubics=[mul(equal_weights([(i,)]),H) for i in range(10)]
    assert all(z and not mul(z,D) for z in cubics)
    for root in (2,4):
        # Each rank lower bound below meets the upper bound certified by
        # explicit kernel vectors. The two substitutions are consistency checks.
        assert rank_mod_7(image(rows,5,1,root))==5
        assert rank_mod_7(image(rows,5,2,root))==9
        assert rank_mod_7(image([H],10,1,root))==10
        for a,nullity in [(1,0),(2,1),(3,10)]:
            assert rank_mod_7(image([D],10,a,root))==comb(10,a)-nullity
    print("One block. Row kernel dimensions in degrees 1 and 2 are 0 and 1.")
    print("Two blocks. Multiplication kernel dimensions in degrees 1, 2 and 3 are 0, 1 and 10.")
    print("The ten variable multiples of the block difference span the cubic kernel.")
    for n in (3,4,5):
        assert rank_mod_7([{i:1 for i in range(n) if i!=j} for j in range(n)])==n
    print("Sections 12.5 and 12.6. All-but-one sum matrices have full rank for sizes 3, 4 and 5.")
if __name__=='__main__':check()
