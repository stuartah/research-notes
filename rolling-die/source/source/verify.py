"""Finite certificates for the common construction. Python >=3.10, assertions on.
All coordinates in code are (row, column). N,E,S,W are 0,1,2,3.
No source from the template search or list compiler is imported.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from itertools import product
from collections import Counter
A=(1,2,3)
N,E,S,W=range(4)
def step(z,d):
    y,x=z
    return ((y-1,x),(y,x+1),(y+1,x),(y,x-1))[d]
def roll(p,d):
    t,e,s=p
    return ((s,e,7-t),(7-e,t,s),(7-s,e,t),(e,7-t,s))[d]
def move(p,d,n):
    for _ in range(n%4):p=roll(p,d)
    return p
def bg(y,x):return move(move(A,E,x),S,y)
def color(t):return min(t,7-t)
J='156215 354413 164455 455664 613322 322113 164112 453533 626665 444244 151112 331533 622215 456444 666562 323333 156215'.split()
F='166215 454464 611222 322113 164455 446314 626512 336413 156215'.split()
C='1562 6444 5515 1463'.split()
def extended(kind):
    if kind=='C':return C
    return [(str(bg(y,-1)[0]) if kind=='J' else '')+row+
            ''.join(str(bg(y,x)[0]) for x in range(6,7 if kind=='J' else 8))
            for y,row in enumerate(J if kind=='J' else F)]
def data(kind):
    rows=extended(kind);h,w=len(rows),len(rows[0])
    cells={(y,x):int(d) for y,r in enumerate(rows)for x,d in enumerate(r)}
    ports={(0,x):1 for x in range(w)} if kind!='F' else {}
    if kind!='C':ports.update({(h-1,x):4 for x in range(w)})
    terminals=set(ports)
    if kind=='F':terminals|={(0,0),(0,1)}
    deg={v:2-int(v in terminals) for v in cells}
    avail={(v,k)for v in cells for d in [E,S] if (k:=step(v,d))in cells
           and color(cells[v])!=color(cells[k])}
    if kind=='F':
        for x in range(2):assert [t for t in avail if (0,x)in t]==[((0,x),(1,x))]
    return cells,ports,deg,avail
def force(deg,avail):
    yes=set()
    while True:
        changed=False
        for p in deg:
            I={e for e in avail if p in e}
            assert 0<=deg[p]<=len(I)
            if I and deg[p] in (0,len(I)):
                if deg[p]:
                    yes|=I
                    for a,b in I:deg[a]-=1;deg[b]-=1
                avail-=I;changed=True
        if not changed:return yes,avail
def components(kind,edges):
    cells,ports,degree,_=data(kind)
    mask={v:ports.get(v,0) for v in cells}
    for p,q in edges:
        d=E if p[0]==q[0] else S
        mask[p]|=1<<d;mask[q]|=1<<(d^2)
    unseen=set(cells);pairs={};loops=[]
    for z in sorted(ports):
        if z not in unseen:continue
        p=z;prev=None;word=''
        while True:
            unseen.remove(p)
            nbr=[(d,v)for d in range(4)if mask[p]>>d&1
                 and (v:=step(p,d)) in cells and v!=prev]
            if not nbr:break
            (d,v),=nbr;word+='NESW'[d]
            prev,p=p,v
        assert degree[p]==1
        pairs[z]=(p,word)
    while unseen:
        q=[min(unseen)];unseen.remove(q[0])
        for p in q:
            for d in range(4):
                v=step(p,d)
                if mask[p]>>d&1 and v in unseen:q.append(v);unseen.remove(v)
        loops.append(len(q))
    return mask,pairs,sorted(loops)
def patch(kind,verbose=False):
    cells,ports,deg,avail=data(kind)
    yes,free=force(deg,avail)
    m=len(free)
    assert m==dict(J=6,F=9,C=0)[kind]
    stats=[];answer=[]
    for bits in product(range(2),repeat=m):
        extra={e for e,k in zip(sorted(free),bits) if k}
        counts=Counter(v for e in extra for v in e)
        if any(counts[v]!=deg[v]for v in cells):continue
        mask,paths,loops=components(kind,yes|extra);stats.append(loops)
        if not loops:answer.append((mask,paths))
    assert sorted(stats)==dict(J=[[],[6]],F=[[],[8],[8,16],[24]],C=[[]])[kind]
    (M,paths),=answer
    off=int(kind=='J');expected={}
    if kind=='J':
        expected={(0,0):(16,0),(0,1):(0,2),(0,3):(16,5),(0,4):(16,6),
                  (0,5):(0,6),(0,7):(16,7),(16,1):(16,4),(16,2):(16,3)}
    if kind=='F':
        expected={(8,0):(0,0),(8,1):(0,1),(8,2):(8,3),(8,4):(8,5),(8,6):(8,7)}
    if kind=='C':expected={(0,0):(0,1),(0,2):(0,3)}
    assert {p:q for p,(q,word)in paths.items()}==expected
    if verbose:
        print(kind,'undecided edges',m,'lists of circuit lengths',sorted(stats))
    poses={}
    for z,(t,word) in paths.items():
        p=z;b=bg(z[0],z[1]-off)
        assert b[0]==cells[z];poses[z]=b
        for d in word:
            j='NESW'.index(d)
            b=roll(b,j);p=step(p,j)
            assert b[0]==cells[p] and p not in poses
            poses[p]=b
        assert p==t
        if t in ports:assert b==bg(t[0],t[1]-off)
        if verbose:print(' ',z,'to',p,word,b)
    assert len(poses)==len(M)
    if kind=='F':assert poses[0,0]==A
    w=4 if kind=='C' else 6
    return [[M[y,x+off] for x in range(w)] for y in range(len(extended(kind)))]
def cap_seams():
    # Enumerate all possible choices of edges on the left and right
    # of one four-column copy after shifted pairs forbid row 0 on seams.
    cells,ports,deg,avail=data('C')
    def test(deg,edges):
        deg=deg.copy();edges=edges.copy()
        try:yes,left=force(deg,edges)
        except AssertionError:return 0
        assert not left
        return 1
    feasible=[]
    for bits in product((0,1),repeat=4):
        need=deg.copy()
        for k,p in zip(bits,[(1,0),(3,0),(1,3),(3,3)]):need[p]-=k
        if test(need,avail):feasible.append(bits)
    print('cap local nonzero seam choices before parity',feasible[1:])
    assert all(t[:2]==(0,0) for t in feasible if sum(t[:2])%2==sum(t[2:])%2==0)
    assert all(t[2:]==(0,0) for t in feasible if sum(t[:2])%2==sum(t[2:])%2==0)
if __name__=='__main__':
    for kind in 'JFC':patch(kind,True)
    cap_seams()
