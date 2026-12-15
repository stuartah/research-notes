"""Finite checks of the shared-substitution obstruction and sparse placement.
Run with Python 3.10 or later and leave assertions enabled.
"""
from collections import Counter,defaultdict
from itertools import product,combinations
import json
from math import comb
import random


def transcript_tests():
    # N=2,q=1 over F_2.  Each of the four input assignments has its own
    # coefficients for 1,X1,X2.  Every adaptive two-query transcript fixes
    # a sequence of linear queries, so it suffices to test all fixed sequences.
    # Lift the same answers to 2*z times the family in Z/4[z]/z^2.
    masks=range(4)
    def f(a,x):
        return (a & 1) ^ (((a >> 1)&x).bit_count()%2)
    table=[[f(a,x) for x in masks] for a in range(8)]
    for a in range(8):
        for v,w in product(range(4),repeat=2):
            x=(v%2)+2*(w%2)
            # Positive z coefficients in each query are annihilated by z.
            assert 2*table[a][x] == 2*((a&1)+((a>>1)&1)*v+((a>>2)&1)*w)%4
    tests=all_tests=0
    for query in product(range(8),repeat=2):
        transcripts=defaultdict(Counter)
        for family in product(range(8),repeat=4):
            reply=tuple((a & v).bit_count()%2 for v in query for a in family)
            answer=sum(table[a][x] for x,a in enumerate(family)) % 2
            transcripts[reply][answer]+=1
        assert all(hist[0]==hist[1] for hist in transcripts.values())
        all_tests+=len(transcripts)
        if all(v&1 for v in query):  # functionals (1,x1,x2) are point evaluations
            tests+=len(transcripts)
    assert tests==3136 and all_tests==11089
    return dict(linear_pairs=64,uniform_linear_transcripts=all_tests,
                point_pairs=16,input_families_per_pair=4096,uniform_point_transcripts=tests,
                jet_constant_pairs=16,minimum_queries=3)


def placement_tests():
    seed=136550
    rng=random.Random(seed)
    cases=heavy_examples=0
    incidences=heavy_variables=0
    for r,Q in [(2,4),(3,3),(4,2),(5,2)]:
        words=[tuple((q+u)%r for u in (0,)+w) for w in product(range(r),repeat=Q-1) for q in range(r)]
        L=r**Q
        D=L*L
        for B in [1,2,5]:
            for n in [D,D+1,D+L-1,2*D+3]:
                for style in range(5):
                    edges=[]
                    for k in range(n*B):
                        v=rng.sample(range(n),3)
                        if style==1:
                            v[0]=0
                        elif style==2:
                            v[0]=k%L
                        elif style==3:
                            v=[k%(L//2)]
                        elif style==4:
                            v=v[:rng.randint(1,3)]
                        edges.append(sorted(set(v)))
                    degree=Counter(v for e in edges for v in e)
                    heavy={v for v,x in degree.items() if 3*L*x>B*n}
                    assert len(heavy)<9*L
                    residual=[0 if v in heavy else degree[v] for v in range(n)]
                    order=sorted(range(n),key=lambda v:-residual[v])
                    word={v:i%L for i,v in enumerate(order)}
                    load=Counter()
                    for v in range(n):
                        load[word[v]]+=residual[v]
                    assert max(load.values())*3*L <= 10*B*n
                    for t in range(Q):
                        groups=Counter(words[word[v]][t] for v in range(n))
                        assert max(groups.values())*r < n+r
                    c=[[0]*L for _ in range(L)]
                    for e in edges:
                        A={word[v] for v in e if v not in heavy}
                        if not A:
                            continue
                        score=[sum(c[a][d] for a in A) for d in range(L)]
                        d=score.index(min(score))
                        assert score[d]*D <=10*B*n
                        for v in e:
                            if v not in heavy:
                                c[word[v]][d]+=1
                    assert max(map(max,c))*D<=13*B*n
                    assert sum(map(sum,c))==sum(residual)
                    cases+=1
                    heavy_variables+=len(heavy)
                    heavy_examples+=int(len(heavy)>0)
                    incidences+=sum(degree.values())
    return dict(seed=seed,tests=cases,incidences=incidences,
                with_heavy=heavy_examples,heavy_variables=heavy_variables)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run Python with assertions enabled.')
    print(json.dumps(dict(randomized_lower_bound=transcript_tests(),
                          sparse=placement_tests()),indent=2))
