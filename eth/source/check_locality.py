"""Check the deterministic incidence charge and the joint-count inequalities."""
from itertools import combinations
from math import comb
from fractions import Fraction
import json

def partitions(n,cap):
    if not n:
        yield ()
        return
    for p in partitions(n-1,cap):
        for i,g in enumerate(p):
            if len(g)<cap:
                yield p[:i]+(g+(n-1,),)+p[i+1:]
        yield p+((n-1,),)

def run():
    # Fano and eight-point cyclic configurations have three distinct vertices per clause.
    group_checks=label_checks=joint_checks=0
    for n in [7,8]:
        clauses=[{i,(i+1)%n,(i+3)%n} for i in range(n)]
        assert len({tuple(sorted(c)) for c in clauses})==n
        assert all(sum(i in c for c in clauses)==3 for i in range(n))
        for cap in [1,2,3]:
            # Exhaustively find the induced-density constant. Compare all placements
            # of variables and the optimal group of each clause, with up to one free bit.
            den=Fraction(1)
            for k in range(1,cap+1):
                for group in combinations(range(n),k):
                    vals=sorted((len(c.intersection(group)) for c in clauses),reverse=True)
                    for j in range(1,n+1):
                        den=max(den,Fraction(sum(vals[:j]),k+j))
                        group_checks+=1
            for p in partitions(n,cap):
                for v in range(-1,n):
                    local=sum(max(len(c.intersection(set(g)|{v})) for g in p) for c in clauses)
                    assert local<=den*2*n+3*(v>=0)
                    label_checks+=1
    for x in range(1,28):
        for v in range((x+2)//3,x+1):
            for q in range(1+x//6):
                for y in range(0,30):
                    joint=sum(comb(v,j)*comb(x-j+y,y) for j in range(q+1))
                    j=min(v//2,q)
                    lo=comb(v,j)*comb(x-j+y,y)
                    assert lo<=joint<=sum(comb(v,i) for i in range(q+1))*comb(x+y,y)
                    assert joint>=comb(x+y,y)
                    joint_checks+=1
    return dict(induced_subsets_by_size=group_checks,placement_and_bit_cases=label_checks,
                joint_count_cases=joint_checks)
if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    print(json.dumps(run(),indent=2))
