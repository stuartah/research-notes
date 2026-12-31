"""Independent abstract global checks for TOPP 68. Python 3, no packages.

This checks individual connector strand incidence, not the digit solver.
All side orders are clockwise at disks. Joining facing intervals reverses order.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from itertools import product
from collections import defaultdict, Counter
from random import Random

ML=[(0,5),(1,2),(3,4),(6,7),(8,9)]
MR=[(4,9),(0,1),(2,3),(5,6),(7,8)]
match=[ML,MR]

class Links:
    def __init__(self):
        self.ad=defaultdict(list)
    def link(self,x,y):
        self.ad[x].append(y); self.ad[y].append(x)
    def components(self,singles=()):
        todo=set(self.ad)|set(singles)
        out=[]
        while todo:
            seen={todo.pop()}; stack=list(seen)
            while stack:
                for y in self.ad[stack.pop()]:
                    if y in todo: todo.remove(y); seen.add(y); stack.append(y)
            out.append(seen)
        return out
    def circles(self):
        assert all(len(q)==2 for q in self.ad.values())
        return len(self.components())

def internal_circles(exterior,choice):
    a=Links()
    for x,y in exterior.items():
        if x<y:a.link(x,y)
    for v,j in enumerate(choice):
        for x,y in match[j]:a.link((v,x),(v,y))
    return a.circles()

def operations(exterior,rootpin=4):
    # Expose each switch via nested cups in counterclockwise pin order.
    seq=[]; live=[]; disks=set()
    def add(i,v,p):
        disks.add(v)
        order=[(4-k)%10 for k in range(10)]
        r=order.index(p)
        seq.extend(('b',i+k) for k in range(5+r))
        seq.append(('s',i+r+5,v))
        seq.extend(('d',i+k) for k in reversed(range(r)))
        live[i:i]=[(v,k) for k in order[r:]+order[:r]]
    add(0,0,rootpin)
    while True:
        for i,t in enumerate(live):
            v,p=exterior[t]
            if v not in disks: break
        else: break
        add(i+1,v,p)
        assert exterior[live[i]]==live[i+1]
        seq.append(('d',i)); del live[i:i+2]
    if 10*len(disks)!=len(exterior):return None
    while live:
        i=next((j for j in range(len(live)-1) if exterior[live[j]]==live[j+1]),None)
        assert i is not None,('nonplanar',live,exterior)
        seq.append(('d',i)); del live[i:i+2]
    return seq

def lanes(seq):
    n=maxn=0
    for op,i,*rest in seq:
        if op=='b':assert 0<=i<=n;n+=2
        elif op=='d':assert 0<=i<=n-2;n-=2
        else:assert op=='s' and 0<=i<=n-5
        maxn=max(n,maxn)
    assert n==0 and seq[-1]==('d',0)
    W=max(16,8*((maxn+8+7)//8))
    out=[]
    def slide(i,k,right):
        # Shift the single wire from left to right (or vice versa).
        base=[(0,'A'),(0,'A'),(0,'D')]+([(2,'D')] if k==4 else [])
        for off,g in base:
            if not right:
                off=2*k-5-off
                g={'A':'B','D':'C'}[g]
            out.append((i+off,g))
    for op,i,*rest in seq[:-1]:
        if op=='b':
            for j in reversed(range(i,n)):slide(j,4,True)
            for j in range(i+2,n+2):slide(j,3,False)
            n+=2
        elif op=='d':
            for j in reversed(range(i+2,n)):slide(j,3,True)
            out.append((i,'C'))
            for j in range(i,n-2):slide(j,4,False)
            n-=2
        else:out.append((i,rest[0]))
    assert n==2
    for j in range(0,W,8):slide(j+1,3,True)
    for j in range(7,W-1,8):out.append((j,'C'))
    return W,out

# Ports numbered top left-to-right then bottom left-to-right.
Aops=[(0,1),(4,5),(2,10),(3,11),(6,9),(7,8)]
def reflect(g):
    def f(x):return (x//6)*6+5-x%6
    return [(f(i),f(j))for i,j in g]
def invert(g):
    return [((i+6)%12,(j+6)%12) for i,j in g]
joins={'A':Aops,'B':reflect(Aops),'C':invert(Aops),'D':invert(reflect(Aops))}
def physical(W,out,choice):
    # Trace all components without storing vertical paths.
    r=list(i^1 for i in range(W));loops=0
    for x,g in out:
        if g in joins:
            k=6; P=joins[g]
        else:
            k=5; P=[(a if a<5 else 14-a,b if b<5 else 14-b) for a,b in match[choice[g]]]
        assert 0<=x<=W-k
        r.extend([-1]*k)
        for a,b in P:
            u=x+a if a<k else W+a-k
            v=x+b if b<k else W+b-k
            p,q=r[u],r[v]
            if p==v:
                loops+=1
            else:
                if p<0:p=u
                if q<0:q=v
                r[p]=q;r[q]=p
        outlegs=r[W:]
        for j,p in enumerate(outlegs):
            if p<W:
                assert not x<=p<x+k
                r[p]=x+j
            else:p=p-W+x
            r[x+j]=p
        del r[W:]
    for x in range(0,W,2):
        if r[x]==x+1:loops+=1
        else:r[r[x]],r[r[x+1]]=r[x+1],r[x]
    return loops

def grid_exterior(vertices,arcs,cut):
    # Split each vertex. The incoming and outgoing orderings are induced
    # by the unique edge of opposite polarity in the degree-three case.
    incoming={}; outgoing={}
    for i,u in enumerate(vertices):
        x,y=u
        nb=[(x,y+1),(x+1,y),(x,y-1),(x-1,y)]
        nb=[vertices.index(w) for w in nb if w in vertices]
        def group(pred):
            k=next(k for k,j in enumerate(nb) if not pred(j))
            return [j for j in nb[k+1:]+nb[:k] if pred(j)]
        incoming[2*i]=[2*j+1 for j in group(lambda j:(j,i) in arcs)]
        outgoing[2*i+1]=[2*j for j in group(lambda j:(i,j) in arcs)]
        incoming[2*i+1]=[2*i] if i!=cut else []
        outgoing[2*i]=[2*i+1] if i!=cut else []
    switches=[v for v in outgoing if len(outgoing[v])==2]
    a=Links()
    def disk(contacts):
        assert contacts
        for m,t in enumerate(contacts):a.link((contacts[m-1],1),(t,0))
    # The inner strip of each pair goes to the copy disk.
    ends={}
    for u,I in incoming.items():
        main=[];copy=[]
        for k,v in enumerate(I):
            m,c=(v,u,'main'),(v,u,'copy')
            main.append(m);copy.append(c)
            ends[v,u]=[c,m] if k==0 else [m,c]
        if outgoing[u]:main.append(('root',u))
        disk(main)
        if copy:disk(copy)
    for v,O in outgoing.items():
        if not O:continue
        contacts=[('root',v)]+[t for u in O for t in ends[v,u]]
        if len(O)==1:
            # Reverse each pair to preserve strip orientation.
            for k,t in enumerate(contacts):
                a.link((contacts[k-1],0),(t,1))
        else:
            j=switches.index(v)
            for k,t in enumerate(contacts):
                for side in (0,1):
                    a.link((t,1-side),(j,(4+2*k+side)%10))
    ext={};fixed=0
    for comp in a.components():
        pins=[p for p in comp if len(a.ad[p])==1]
        if pins:
            x,y=pins;ext[x]=y;ext[y]=x
        else:fixed+=1
    assert len(ext)==10*len(switches)
    return ext,fixed,switches,outgoing

def check_graph(V,A,cut,cnt):
    ext,fixed,sw,O=grid_exterior(V,A,cut)
    seq=operations(ext) if sw and not fixed else None
    if seq: W,out=lanes(seq)
    cnt['split instances']+=1
    cnt['switch instances']+=int(seq is not None)
    cnt['preprocessed switches']+=int(bool(sw and not seq))
    cnt['no switch']+=int(not sw)
    N=2*len(V); good=[]
    for choice in product((0,1),repeat=len(sw)):
        cfg=dict(zip(sw,choice))
        tree=Links()
        succ={}
        for v,J in O.items():
            if not J:continue
            # Context after pin 4 is chosen by MR, the second by ML.
            u=J[1-cfg[v]] if v in cfg else J[0]
            tree.link(v,u);tree.link(v,u+N)
            if v%2:succ[v//2]=u//2
        cc=len(tree.components(set(range(2*N))-{N+2*cut+1}))
        expected=2*cc-1
        assert fixed+internal_circles(ext,choice)==expected
        node=0;seen=set()
        while node not in seen:seen.add(node);node=succ[node]
        hc=node==0 and len(seen)==len(V)
        assert hc==(expected==1)
        if seq:
            assert physical(W,out,choice)==expected
            cnt['compiled settings']+=1
        elif sw:assert not hc
        if hc:good.append((choice,succ))
        cnt['source settings']+=1
    cnt['Hamiltonian settings']+=len(good)
    if len(V)==20:
        assert len(good)==2 and sum(x!=y for x,y in zip(good[0][0],good[1][0]))==4
    for c,d in good:
        for e,f in good:
            assert sum(x!=y for x,y in zip(c,e))==sum(d[x]!=f[x] for x in d)

def check_core():
    masks=[]
    for word in product((0,1),repeat=4):
        a=Links();edges=set()
        for k,side in enumerate(word):
            x=4*side
            pairs=[(2*k,x,2*k+1,x)]
            for y in (2*k,2*k+1):
                for i in [1-side,3-side]:
                    pairs.append((y,i,y,i+1))
            for y,i,z,j in pairs:a.link((y,i),(z,j));edges.add((y,i,z,j))
            if k:
                for i in range(5):a.link((2*k-1,i),(2*k,i))
        pairs=set()
        for C in a.components():
            pins=sorted([x if y==0 else 9-x for y,x in C if y in (0,7)])
            if not pins:break
            assert len(pins)==2;pairs.add(tuple(pins))
        else:
            assert word in ((0,1,0,1),(1,0,1,0))
            assert pairs==set(match[word[0]])
            masks.append(edges)
    assert len(masks)==2 and len(masks[0]^masks[1])==40

def run():
    check_core()
    cnt=Counter()
    for k in (1,2):
        W,out=lanes([('b',0),('d',0)]*k)
        assert physical(W,out,[])==k
    for dx,dy,gone in [(2,2,()),(2,3,()),(2,4,()),(3,3,((1,1),)),(4,3,((1,1),(2,1)))]:
        V=[v for v in product(range(dx),range(dy)) if v not in gone]
        E=[(i,j) for i,(x,y) in enumerate(V) for j,(a,b) in enumerate(V) if abs(x-a)+abs(y-b)==1 and i<j]
        assert all(2<=sum(i in e for e in E)<=3 for i in range(len(V)))
        for bits in product((0,1),repeat=len(E)):
            A={e if b else e[::-1] for e,b in zip(E,bits)}
            if any(not any(i==k for i,j in A) or not any(j==k for i,j in A) for k in range(len(V))):continue
            for cut in range(len(V)):check_graph(V,A,cut,cnt)
    print('Four-core matchings, 40 changed edges, fixed diagrams and the six-lane compiler passed.')
    for k,v in sorted(cnt.items()):print(k,v)



def stress():
    rng=Random(831738)
    stats=Counter()
    for n in range(1,6):
        for k in range(10):
            ext={}
            def pair(x,y):
                ext[x]=y;ext[y]=x
            def cap(L):
                if not L:return
                d=rng.randrange(1,len(L),2)
                pair(L[0],L[d])
                cap(L[1:d]);cap(L[d+1:])
            pending=[]
            for v in range(n):
                start=rng.randrange(10)
                L=[(v,(i+start)%10) for i in range(10)]
                for t in reversed(pending):pair(t,L.pop(0))
                if v<n-1:
                    j=rng.randrange(0,len(L)-1,2)
                    cap(L[:j]);pending=L[j:j+2];cap(L[j+2:])
                else:cap(L)
            seq=operations(ext,k)
            W,out=lanes(seq)
            stats['max width']=max(W,stats['max width'])
            stats['max sequential operations']=max(len(out),stats['max sequential operations'])
            stats['diagrams']+=1
            for choice in product((0,1),repeat=n):
                assert physical(W,out,choice)==internal_circles(ext,choice)
                stats['settings']+=1
    print('Synthetic connected planar examples with self-loops and parallel edges')
    for k,v in sorted(stats.items()):print(k,v)


def cube():
    # Induced subdivision of cube. Two squares of four alternating tails
    # and heads. Four rim-to-rim paths are forced, two along the outside.
    V=list(product(range(4),range(2)))+list(product([0,3],[-1,2]))+list(product(range(4),[-2,3]))
    A=set()
    for a in (0,2):
        for x in (a,a+1):
            for y in (0,1):
                v=(x,y)
                if (x+y)%2==1:
                    A.add((V.index(v),V.index((x,1-y))))
                    A.add((V.index(v),V.index((a+a+1-x,y))))
    for y,r in [(0,-2),(1,3)]:
        for P in [[(0,y),(0,y*3-1),(0,r),(1,r),(2,r),(3,r),(3,y*3-1),(3,y)],[(1,y),(2,y)]]:
            if sum(P[0])%2:P.reverse()
            for x,z in zip(P,P[1:]):A.add((V.index(x),V.index(z)))
    assert len(A)==sum(abs(x-a)+abs(y-b)==1 for i,(x,y) in enumerate(V) for a,b in V[i+1:])
    ct=Counter()
    for cut in range(len(V)):check_graph(V,A,cut,ct)
    assert ct['Hamiltonian settings']==2*len(V)
    print('Two-solution cube subdivision tested at all 20 cuts',dict(ct))
if __name__=='__main__':
    run()
    stress()
    cube()
