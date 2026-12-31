"""Local consistency tests for the triples case in Section 12.
Run python3 source/check_triples.py with SymPy. No external files or network required.
These are tests of selected steps, not a proof of the upper bound.
"""
from itertools import combinations as choose
from math import prod
from collections import Counter
import sympy as sy

def edge(i,j):
    return tuple(sorted((i,j)))

def clique(points):
    return {edge(i,j) for i,j in choose(points,2)}

def mul(a,b):
    c=Counter()
    for S,x in a.items():
        for T,y in b.items():
            if not S & T:
                c[S|T]+=x*y
    return {S:sy.expand(v) for S,v in c.items() if sy.expand(v)!=0}

def add(*terms):
    c=Counter()
    for a in terms:
        c.update(a)
    return {S:sy.expand(v) for S,v in c.items() if sy.expand(v)!=0}

def reduce_mod(a,poly,z):
    ans={}
    for S,v in a.items():
        r=sy.rem(v,poly,z)
        if r!=0:
            ans[S]=r
    return ans

def minimum_cover(n,sets):
    masks=[sum(1<<x for x in S) for S in sets]
    for k in range(n+1):
        for choice in choose(range(n),k):
            cover=sum(1<<j for j in choice)
            if all(cover&m for m in masks):
                return k

def matching_weights(points,weights):
    u,v,w,r=points
    return {frozenset(pair):weight for match,weight in zip(
        [((u,v),(w,r)),((u,w),(v,r)),((u,r),(v,w))],weights) for pair in match}

omega=sy.symbols('omega')
def block(points):
    return add({frozenset([points[0],i]):1 for i in points[1:]},
               matching_weights(points[1:],(1,omega,omega**2)))

U,V=block(range(5)),block(range(5,10))
A=matching_weights(range(10,14),(1,omega,omega**2))
s={frozenset([i]):1 for i in range(10,14)}
P,R=add(U,V,A),mul(add(U,{S:-v for S,v in V.items()}),s)
assert not reduce_mod(mul(P,R),omega**2+omega+1,omega)
assert minimum_cover(14,set(P))==minimum_cover(14,set(P)|set(R))==11
print("Q(omega): 14 vertices, product zero, pair and joint costs 11.")
T=add(U,block(range(4,9)))
assert not reduce_mod(mul(T,mul(T,T)),omega**2+omega+1,omega)
assert minimum_cover(9,set(T))==7
print("Q(omega): blocks sharing a vertex have cube zero and cost 7.")

# All one/two vertex deletions in the three possible high-cost cube-zero graphs.
types=[(set(range(5)),set(range(5,9))),
       (set(range(5)),set(range(5,10))),
       (set(range(5)),set(range(4,9)))]
def parts(H):
    p=[]
    for i,j in H:
        ij={i,j}
        adj=[S for S in p if S&ij]
        p=[S for S in p if S not in adj]+[ij.union(*adj)]
    return p
cnt=Counter()
for left,right in types:
    G=clique(left)|clique(right)
    for count in [1,2]:
        for removed in choose(sorted(left|right),count):
            W=left|right
            Y=W-set(removed)
            H=G&clique(Y)
            if any(len(S)==5 and clique(S)<=H for S in parts(H)):
                continue
            if count==1:
                if len(parts(H))==2:
                    assert sorted(map(len,parts(H)))==[4,4]
                    cnt["one, two fours"]+=1
                else:
                    assert sorted([len(left&Y),len(right&Y)])==[4,5]
                    assert left&right&Y
                    cnt["one, overlap"]+=1
                continue
            if edge(*removed) not in G:
                continue
            assert sorted([len(left&Y),len(right&Y)]) in [[3,4],[3,5]]
            tri=left&Y if len(left&Y)==3 else right&Y
            assert clique(tri|set(removed))<=G
            cnt["two adjacent, shared" if left&right&Y else "two adjacent, disjoint"]+=1
print("Deletions after excluding separate five-cliques:",dict(cnt))

# Enumerate ALL choices for adjoining TWO crossing vertices to each fixed exterior.
# Enumerating two maximal clique vertex sets reconstructs the edge sets (orders 9,10).
for sizes,shared in [((3,4),0),((3,5),1)]:
    Y=set(range(7))
    tri=set(range(3))
    other=set(range(3-shared,7))
    exterior=clique(tri)|clique(other)
    count=0
    for a in choose(range(9),5):
        for k in [4,5]:
            for b in choose(range(9),k):
                if set(a)|set(b)!=set(range(9)):
                    continue
                G=clique(a)|clique(b)
                if G&clique(Y)!=exterior:
                    continue
                count+=1
                see=[any(edge(x,y) in G for y in tri) for x in (7,8)]
                assert any(see)
                if all(see):
                    assert clique(tri|{7,8})<=G
                if shared:
                    assert all(see)
    assert count
    print("Fixed exterior",sizes,"shared",shared,"ordered extensions",count)

# Nonvacuity of the seven-point lemma, with a weighted cycle.
z=sy.symbols('z')
Q={frozenset([i,j]):z if j-i in [1,6] else 1 for i,j in choose(range(7),2)}
Q2=mul(Q,Q)
Q3=mul(Q,Q2)
assert len(Q3)==7 and len(set(Q3.values()))==1
poly=sy.Poly(next(iter(Q3.values()))/6,z,domain=sy.QQ)
assert poly.eval(0)!=0 and poly.degree()==3
def kernel_matrix(Q2):
    return sy.Matrix([[Q2.get(frozenset(S)-{i},0) if i in S else 0 for i in range(7)]
                      for S in choose(range(7),5)])
K=kernel_matrix(Q2)
for dim in [7,6]:
    ok=False
    for rows in choose(range(21),dim):
        det=K[list(rows),:dim].det(method="domain-ge")
        if sy.gcd(poly,sy.Poly(det,z)).degree()==0:
            ok=True
            break
    if ok:
        break
assert ok
print("Cycle example, cube polynomial",poly.as_expr(),", square multiplication rank at least",dim)
print("All selected checks passed.")

