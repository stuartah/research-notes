"""Recover all matchings from colors. Uses no table of internal edges.
Coordinates are (row, column), with port rows -1 and 17.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from itertools import product
from collections import defaultdict,Counter
from verify import step,move,roll,color,A,E,N,S,W

def edge(u,v):return tuple(sorted([u,v]))
def realizations(P,y):
    vertices={(i,j)for i in (y,y+1) for j in range(5)}
    def rec(U):
        if not U:
            yield set()
            return
        v=min(U)
        for d in (S,E):
            w=step(v,d)
            if w in U and color(P[v][0])!=color(P[w][0]):
                for m in rec(U-{v,w}):yield m|{edge(v,w)}
    return list(rec(vertices))
def incidence(F):
    g=defaultdict(list)
    for v,w in F:g[v].append(w);g[w].append(v)
    pins={(-1,i):i for i in range(5)}|{(17,i):9-i for i in range(5)}
    assert len(g)==95 and all(len(g[v])==2-int(v in pins) for v in g)
    todo=set(g);pairs=[]
    while todo:
        q=[min(todo)];todo.remove(q[0])
        for v in q:
            for w in g[v]:
                if w in todo:q.append(w);todo.remove(w)
        ends=sorted(pins[v] for v in q if v in pins)
        if not ends:return None
        assert len(ends)==2
        pairs.append(tuple(ends))
    return tuple(sorted(pairs))
def clues(P,F):
    g=defaultdict(list);counts=Counter()
    for u,v in F:
        d,=[d for d in range(4)if step(u,d)==v]
        assert roll(P[u],d)==P[v]
        g[u].append(d);g[v].append(d^2)
    for (y,x),ds in g.items():
        if 0<=y<17:
            assert len(ds)==2
            for i,z in enumerate((y,x)):counts[i,z,tuple(sorted(ds))]+=1
    return counts
def check(a):
    P={};F=set()
    for x in range(5):
        for y in (-1,17):P[y,x]=move(move(A,E,a+x),S,y)
        for k in range(4):
            c=move(move(A,E,a),S,k)
            P[5*k,x]=move(c,E,x)
            for j in range(1,5 if k!=3 else 2):
                P[5*k+j,x]=move(move(roll(c,S),E,x),S,j-1)
        for y in range(-1,17):
            if y not in (0,5,10,15):F.add(edge((y,x),(y+1,x)))
    m=[realizations(P,y)for y in (0,5,10,15)]
    assert [len(q)for q in m]==[3]*4
    good={}
    for part in product(*m):
        cover=F.union(*part)
        pairs=incidence(cover)
        if pairs is not None:
            assert pairs not in good
            good[pairs]=cover
    L=((0,5),(1,2),(3,4),(6,7),(8,9))
    R=((0,1),(2,3),(4,9),(5,6),(7,8))
    assert set(good)=={L,R}
    assert len(good[L]^good[R])==40
    assert clues(P,good[L])==clues(P,good[R])
    print('Phase',a,'81 covers, two without circuits, pairings L and R, 40 changed edges, poses and counts agree.')
if __name__=='__main__':
    for a in range(4):check(a)

