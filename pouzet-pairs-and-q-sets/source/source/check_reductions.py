"""Supplementary checks on Sections 12.4 through 13. Use Python 3 with assertions."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, comb

def op(x, weights, raising):
    y = Counter()
    for t, coefficient in x.items():
        for i, a in enumerate(weights):
            if bool(t & (1 << i)) != raising:
                y[t ^ (1 << i)] += a*coefficient
    return y

def operators(n):
    b = n//2
    L = tuple((1, -2, 3, -4)[i%4] for i in range(n))
    reciprocal = tuple(12//w for w in L)
    def raise_j(x):
        for _ in range(n-2*b+1):
            x=op(x,L,True)
        return x
    def lower(x):
        return op(x,reciprocal,False)
    count=0
    for a in combinations(range(n),b):
        x={sum(1<<i for i in a):1}
        assert lower(raise_j(x)) == raise_j(lower(x))
        count+=1
    return count

# Cost of the remaining components when one has last exponent two.
for s in [3,4]:
    a=s-2
    q=s+1
    cap=4 if a==1 else max(4*a-1,a+q+1)
    assert cap==4*a
    assert (4*s-2)-cap==6 and 6+(4*a-1)==(4*s-2)-1
print("12.4. Both costs checked for residual exponents 1 and 2.")

endpoints=[]
for s in [3,4]:
    for u in range(2,4*s+1,2):
        v=4*s-u
        assert 2*s-u//2==v//2
        assert 2*(s-1)-(u//2-1)==v//2-1
        for a in range(u//2-1):
            assert u>=2*a+1 and u>=2*(a+1)+2
        if v>=2 and u>=10:
            endpoints.append((s,u,v))
assert endpoints==[(3,10,2),(4,10,6),(4,12,4),(4,14,2)]
print("12.5. Remaining (s,u,v)",endpoints)
for r0,r1 in product(range(4),repeat=2):
    if r0>=r1:
        assert 10-r0-r1>=4
print("12.5. At least four indices survive two basis removals.")

for m in permutations(range(-3,4),3):
    k=(m[1]-m[2],m[2]-m[0],m[0]-m[1])
    assert all(k) and sum(k)==0 and sum(a*b for a,b in zip(k,m))==0
sizes=(4,4,6)
patterns={}
for p in range(5):
    low=tuple((a+p+1)//2 for a in sizes)
    deg=[z for z in product(*(range(c,n+1) for n,c in zip(sizes,low))) if sum(z)==8+p]
    if deg:
        patterns[p]=deg
assert list(patterns)==[0,2] and patterns[2]==[(3,3,4)]
assert patterns[2][0][0]-2==1
x={0:1}
for j in range(4):
    x=op(x,(1,1,1,1),True)
assert x=={15:24}
print("12.6. Group degrees before the U^3 contradiction",patterns)
counts=[operators(n) for n in range(15)]
print("12.6. Weighted raising and lowering identity on",sum(counts),"middle monomials for n=0,...,14.",counts)
# In (P-M)^(h+s) Z, a surviving monomial must use at most
# h copies of P and at most s copies of M. Verify the multiplier.
for h,s in product(range(11),repeat=2):
    choices=[(i,h+s-i) for i in range(h+s+1) if i<=h and h+s-i<=s]
    assert choices==[(h,s)]
    assert comb(h+s,s)*factorial(s)==factorial(h+s)//factorial(h)
assert (-1)**3*comb(4,3)*factorial(3)==-24
print("13. Checked the binomial multiplier for 121 pairs (h,s), including -24.")
# Nonzero tests for the complete coefficient identity (9).
# Z is a product of q differences on disjoint pairs in X.
# P=L_X (L_Y + t L_X). The h unused variables in X imply P^(h+1) Z=0.
def mul(p,q):
    c=Counter()
    for a,r in p.items():
        for b,t in q.items():
            if not a&b:
                c[a|b]+=r*t
    return {a:r for a,r in c.items() if r}
def power(p,k):
    start={0:1}
    for _ in range(k):
        start=mul(start,p)
    return start
def coef(p,T,S):
    return {a^T:r for a,r in p.items() if a&S==T}
def scaled(p,f):
    return {a:r*f for a,r in p.items()}
def test(q,h,s,t):
    m=2*q+h
    n=m+h+s
    X={1<<j:1 for j in range(m)}
    Y={1<<j:1 for j in range(m,n)}
    P=mul(X,Y | (scaled(X,t) if t else {}))
    Z={0:1}
    for j in range(q):
        Z=mul(Z,{1<<(2*j):1,1<<(2*j+1):-1})
    assert not mul(power(P,h+1),Z) and mul(power(P,h),Z)
    # Choose one term of Z and compare precisely the two sides of (9).
    S=sum(1<<(2*j) for j in range(s))
    D=coef(P,0,S)
    M={a:w for a,w in P.items() if a&S}
    assert not power(M,s+1)
    if t and s>=2:
        assert any((a&S).bit_count()==2 for a in M)
    top={S:factorial(s)}
    for j in range(s):
        top=mul(top,coef(P,1<<(2*j),S))
    assert top==power(M,s)
    assert mul(power(D,h+s),Z)==scaled(mul(top,mul(power(P,h),Z)),(-1)**s*comb(h+s,s))
    left=mul(power(D,h+s),coef(Z,S,S))
    C=coef(Z,0,S)
    for j in range(s):
        C=mul(C,coef(P,1<<(2*j),S))
    factor=(-1)**s*factorial(h+s)//factorial(h)
    right=scaled(mul(power(D,h),C),factor)
    assert left==right and left
    assert h==0 or left!=scaled(C,factor)
    return len(left),factor
for settings in [(2,0,0),(2,1,1),(3,0,2),(4,0,3),(5,0,4),(4,1,3),(3,2,2)]:
    cases=[test(*settings,t) for t in [0,2,-3]]
    assert len(set(cases))==1
    print("Equation (9). For (degree,h,s)", settings, "at t = 0, 2, -3, support size and multiplier are", cases[0])

# Compare the rational normalization of the matching example.
for q in range(1,101):
    for j in range(q+1):
        assert factorial(q)==comb(q,j)*factorial(j)*factorial(q-j)
print("Matching example normalization through q = 100 passed.")
