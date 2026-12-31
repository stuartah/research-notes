"""Small witnesses. This file uses its own six-face die and grid search.
Coordinates here are (row, column). No other local files required.
"""
from itertools import pairwise
from pathlib import Path
import sys
# top, north, east, south, west, bottom
A=(1,4,2,3,5,6)
MIRROR=(1,3,2,4,5,6)
D={'N':(-1,0),'E':(0,1),'S':(1,0),'W':(0,-1)}
def roll(p,d):
    t,n,e,s,w,b=p
    return dict(N=(s,t,e,b,w,n),E=(w,n,t,s,b,e),
                S=(n,b,e,t,w,s),W=(e,n,b,s,t,w))[d]
def step(v,d):return (v[0]+D[d][0],v[1]+D[d][1])
def poses(p):
    q={p}
    while True:
        r=q|{roll(a,d) for a in q for d in D}
        if r==q:break
        q=r
    assert len(q)==24
    return sorted(q)
def edge(u,v):return tuple(sorted((u,v)))
def trace(n,word,p=A,cycle=False):
    v=(0,0);start=p
    cells={};edges=set();rr=[0]*n;cc=[0]*n
    for j,d in enumerate(word):
        assert v not in cells
        cells[v]=p
        if (j or cycle) and word[j-1]!=d:rr[v[0]]+=1;cc[v[1]]+=1
        z=step(v,d)
        edges.add(edge(v,z));v=z;p=roll(p,d)
    if cycle:assert v==(0,0) and p==start
    else:assert v not in cells;cells[v]=p
    assert set(cells)=={(y,x)for x in range(n)for y in range(n)}
    return cells,edges,rr,cc,v
def board(t):return {v:p[0] for v,p in t[0].items()}
def routes(labels,base=A,cycle=False):
    # Fix the upper-left start and first east step only for cycles.
    # Every cycle uses both edges incident with this corner.
    ans=set()
    def visit(u,p):
        if len(seen)==len(labels):
            if not cycle:ans.add(frozenset(edges))
            elif step(u,'N')==start and roll(p,'N')==pose:
                ans.add(frozenset(edges+[edge(u,start)]))
            return
        for d in ('E' if cycle and len(seen)==1 else D):
            v=step(u,d)
            if v not in labels or v in seen:continue
            a=roll(p,d)
            if a[0]==labels[v]:
                seen.add(v);edges.append(edge(u,v))
                visit(v,a)
                seen.remove(v);edges.pop()
    for start in ([(0,0)] if cycle else labels):
        for pose in poses(base):
            if pose[0]!=labels[start]:continue
            seen={start};edges=[]
            visit(start,pose)
    return ans
def extension(n,w,p):
    pre='N'*n+'W'*n+'S'
    for d in pre[::-1]:p=roll(p,dict(N='S',S='N',W='E')[d])
    t,b,e,s,x,z=p
    return (pre+w).translate(str.maketrans('NESW','SWNE')),(t,s,x,b,e,z)
def six_cycles():
    # Every undirected Hamiltonian cycle has one traversal from the
    # top left going east and coming back from (1,0).
    n=6;origin=(0,0);last=(1,0)
    nbr={(i,j):{} for i in range(n) for j in range(n)}
    for v in nbr:nbr[v]={d:step(v,d)for d in D if step(v,d) in nbr}
    total=0;goods=[]
    def visit(v,p,word):
        nonlocal total
        if v==last:
            if len(used)==36:
                total+=1
                if roll(p,'N')==A:goods.append(word+'N')
            return
        for d,z in nbr[v].items():
            if z in used:continue
            if any(u!=last and u not in used and u!=z and
                   not any(t not in used and t!=z for t in nbr[u].values())
                   for u in nbr[z].values()):continue
            used.add(z);visit(z,roll(p,d),word+d);used.remove(z)
    used={origin,(0,1)}
    visit((0,1),roll(A,'E'),'E')
    assert (total,len(goods))==(1072,134)
    print('6 by 6: grid cycles',total,'restoring pose',len(goods))
    word=min(goods,key=lambda w:sum(a!=b for a,b in zip(w[-1:]+w,w)))
    t=trace(6,word,cycle=True);paths=routes(board(t))
    assert {frozenset(t[1]-{e})for e in t[1]}<=paths
    print('Example cycle',word,'cuts',len(t[1]),'all ordinary paths',len(paths))
    return word
words=['EEEEESWSESSSWNNWNNWWWSSSSEEENWWNNES','EEEEESWSESSSWNNWSSWWWNNNNEEESWWSSEN']
labels12=['156262156215', '424444631154', '666512652442', '353542331423', '111562156235', '424444154354', '651212511542', '136413624123', '532454213315', '422614455645', '113132635566', '324556211442']
cycles=['EEESSWNWSSSSENNEEEENESEESSSWSWNNENWWWSESSSWWSESENENESENNENNNNNNWSWNWWWSWNNEEEEEEESSSSSSSSWSESSWNWSWNWSWWWNWSWWWNNESENENWWWNEEEEENWNNWSSWWWNNNNNN', 'EEESSENNEEEEEEESSSSSSSSWSESSWNWSWNWSWWWNWSWWWNNESENENWWWNEEEEENWNNESESSSWWSESENENESENNENNNNNNWSWNWWWSEESEESSSWSWNNENWWNWWWWNNWSSSSENESSWWWNNNNNN']
def sieve(P,Q):
    """Two simultaneous degree passes on states, then on physical edges."""
    B=board(P)
    states={v:{p for p in poses(A)if p[0]==i}for v,i in B.items()}
    counts=[sum(map(len,states.values()))]
    for _ in range(2):
        states={v:{p for p in q if sum(roll(p,d) in states.get(step(v,d),())
                  for d in D)>=2} for v,q in states.items()}
        counts.append(sum(map(len,states.values())))
    assert counts==[576,159,145]
    ed={edge(v,step(v,d))for v,q in states.items()for p in q for d in D
        if roll(p,d) in states.get(step(v,d),())}
    assert len(ed)==153
    fixed=set()
    while True:
        for v in B:
            inc={e for e in ed if v in e}
            left=2-sum(v in e for e in fixed)
            assert 0<=left<=len(inc)
            if inc and left in (0,len(inc)):
                if left:fixed.update(inc)
                ed-=inc
                break
        else:break
    assert fixed==P[1]&Q[1] and ed==P[1]^Q[1]
    print('State counts',counts,'projected edges 153, forced',len(fixed),'undecided',len(ed))
def draw(P,Q):
    slash=chr(92)
    out=['documentclass[border=1pt]{standalone}','usepackage[T1]{fontenc}',
         'usepackage{lmodern,tikz}','definecolor{ink}{HTML}{153B57}',
         'definecolor{route}{HTML}{AE4209}','begin{document}',
         'begin{tikzpicture}[x=6.1mm,y=-6.1mm,font='+slash+'sffamily,line cap=round]']
    for x0,T in ((0,P),(13.2,Q)):
        out+=['begin{scope}[shift={(%s,0)}]'%x0,
              'fill[route!10,rounded corners=2pt] (1.55,1.55) rectangle (6.45,4.45);']
        for k in range(13):
            out.append('draw[black!18,line width=.32pt] (%s,-.5)--(%s,11.5) (-.5,%s)--(11.5,%s);'%((k-.5,)*4))
        for (y,x),(v,u) in sorted(T[1]):
            s='ink!85,line width=1.6pt' if edge((y,x),(v,u))in P[1]&Q[1] else 'route,line width=2.7pt'
            out.append('draw[%s] (%s,%s)--(%s,%s);'%(s,x,y,u,v))
        for (y,x),p in sorted(T[0].items()):
            s='fill=ink,text=white' if (x,y)==(0,0) else 'fill=white'
            out.append('node[inner sep=0pt,circle,minimum size=10pt,%s] at (%s,%s) {%s};'%(s,x,y,p[0]))
        out.append('end{scope}')
    out+=['end{tikzpicture}','end{document}']
    Path(__file__).with_name('cycles.tex').write_text(''.join(slash+i+'\n' for i in out))

def main():
    assert set(poses(A)).isdisjoint(poses(MIRROR))
    starts=[(w,A) for w in words]
    for n in range(6,9):
        P,Q=[trace(n,w,p)for w,p in starts]
        B=board(P)
        assert B==board(Q) and P[2:]==Q[2:] and P[1]!=Q[1]
        assert [v for v in B if P[0][v]!=Q[0][v]]==[P[-1]]
        assert routes(B)=={frozenset(P[1]),frozenset(Q[1])}
        if n==6:
            assert not routes(B,MIRROR)
            flip={v:{3:4,4:3}.get(t,t) for v,t in B.items()}
            assert routes(flip,MIRROR)==routes(B)
            print('Figure 1 with mirror die: zero paths, two after exchanging 3 and 4.')
        print('Side',n,'two ordinary paths, rows',P[2],'columns',P[3])
        starts=[extension(n,w,p) for w,p in starts]
    six_cycles()
    P,Q=[trace(12,w,cycle=True) for w in cycles]
    assert P[0]==Q[0] and len(P[1]^Q[1])==12
    B=board(P)
    assert [''.join(str(B[y,x])for x in range(12))for y in range(12)]==labels12
    diff=P[1]^Q[1]
    assert diff=={edge((y,x),(y,x+1))for y in (2,4)for x in range(2,6)}|{edge((y,x),(y+1,x))for y in (2,3)for x in (2,6)}
    C=routes(B,cycle=True)
    assert frozenset(P[1]) in C and frozenset(Q[1]) in C
    assert len(C)==2
    sieve(P,Q)
    print('Side 12: ordinary cycles',len(C),'poses identical. Changed edges',len(diff))
    print('First',cycles[0])
    print('Second',cycles[1])
    if '--tex' in sys.argv:draw(P,Q)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Run without -O or -OO.")
    main()
