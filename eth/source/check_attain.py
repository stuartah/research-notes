"""Small exact checks for joint attainable dimension and padded intervals."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,prod
from random import Random
import json

def rank(rows):
    base={}
    for row in rows:
        row=list(map(F,row))
        for j in range(len(row)):
            a=row[j]
            if not a:continue
            if j not in base:
                base[j]=[x/a for x in row]
                break
            row=[x-a*y for x,y in zip(row,base[j])]
    return len(base)

def hilbert():
    # J=three columns. Two Boolean coordinates may enter the polynomial
    # directly as well as through A. q=1, M=4.
    rng=Random(43131)
    count=0
    for cols in [((0,0),)*5,((1,1),)*5]+[
            tuple((rng.randint(-1,1),rng.randint(-1,1)) for _ in range(5))
            for _ in range(38)]:
        indep=sum(rank([cols[i] for i in S])==j for j in range(4)
                  for S in combinations(range(3),j))
        def row(x):
            a,b=(sum(z*c[k] for z,c in zip(x,cols)) for k in range(2))
            return [u*a**j*b**l for delta,u in [(0,1),(1,x[3]),(1,x[4])]
                    for j in range(5-delta) for l in range(5-delta-j)]
        H=rank(row(x) for x in product([0,1],repeat=5))
        assert H>=3*indep
        count+=1
    return count

def intervals():
    degcases=positives=restricted=0
    rng=Random(202629)
    for m in range(2,8):
        h=1<<m
        J=[i*i+3 for i in range(m)]
        for R in range(1,m+2):
            b=min(range(R),key=lambda i:(sum(comb(m-1,j) for j in range(i,m,R)),-i))
            # b=m−1 when m=R. A final interval includes virtual weights.
            def scalar(s,T):
                j=s.bit_count()
                L=max(0,j-(j-1-b)%R)
                U=j+(b-j)%R
                z=F(j)-sum(F(T,J[i]) for i in range(m) if s>>i&1)
                return sum((-1)**(k+j)*prod([(z-l)/(k-l)
                                for l in range(L,U+1) if l!=k],start=F(1))
                           for k in range(L,U+1))
            values=[[scalar(s,t) for s in range(h)] for t in [0]+J]
            assert values[0]==[1]*h
            diag=[F(sum(v),h) for v in values]
            # Divide differences at irregularly spaced nodes.
            knots=[0]+J
            d=0
            for k in range(1,m+1):
                diag=[(v-u)/(knots[i+k]-knots[i]) for i,(u,v) in enumerate(zip(diag,diag[1:]))]
                if any(diag):d=k
            assert min(m,R-2)<=d<=R-1,(m,R,b,d)
            degcases+=1
            for i,v in enumerate(values[1:]):
                face=[s for s in range(h) if not(s>>i&1)]
                eig={s:(v[s]+v[s|(1<<i)])/2 for s in face}
                assert all(e>=1 if s.bit_count()%R==b else e==0 for s,e in eig.items())
                positives+=sum(e>0 for e in eig.values())
                keep=rng.sample(face,min(7,len(face)))
                def chi(s,x):return (-1)**((s&x).bit_count())
                K=[[sum(e*chi(s,x^y) for s,e in eig.items()) for x in keep] for y in keep]
                P=[[chi(s,x) for x in keep] for s in face if eig[s]]
                assert rank(K)==rank(P)
                assert rank(K)*len(face)>=len(keep)*len(P)
                restricted+=1
    return dict(degree_cases=degcases,positive_eigenvalues=positives,face_restrictions=restricted)
print(json.dumps(dict(joint_dimensions=hilbert(),**intervals())))
