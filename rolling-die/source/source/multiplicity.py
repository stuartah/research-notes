"""Finite checks for Propositions 9 and 10 on route counts and changed edges.

Enumerate every simple closed square-lattice walk through the origin of length
at most ten, including all rotations, starting points and directions. Then
try the pose assignments induced by all Hamiltonian paths of small rectangles.
Normalizing the first pose only permutes face names. No compiler code is used.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from collections import Counter
from itertools import product
from pathlib import Path
import sys

# Positions are (east,south). A pose lists top, north, east, south, west, bottom.
origin = (1,4,2,3,5,6)
steps = ((0,-1),(1,0),(0,1),(-1,0))

def move(p,d):
    t,n,e,s,w,b = p
    return ((s,t,e,b,w,n), (w,n,t,s,b,e),
            (n,b,e,t,w,s), (e,n,b,s,t,w))[d]

def advance(v,d):
    dx,dy = steps[d]
    return v[0]+dx, v[1]+dy

# Each diagram is specified by the horizontal intervals occupied by its
# two rows of unit squares. Walk its perimeter clockwise from the top left.
def boundary(a,b,c,d):
    def horizontal(delta):
        return 'E'*delta if delta>0 else 'W'*(-delta)
    return (horizontal(b-a)+'S'+horizontal(d-b)+'S'+horizontal(c-d)
            +'N'+horizontal(a-c)+'N')

def read(word):
    p=origin
    for letter in word:
        p=move(p,'NESW'.index(letter))
    return p[0],p[2],p[3]

def short_shapes(draw):
    # Exchanging rows and reflecting columns generate the symmetries of
    # the 3-by-2 bounding box. Interval endpoints are grid coordinates.
    def orbit(t):
        a,b,c,d=t
        return {(a,b,c,d),(c,d,a,b),(3-b,3-a,3-d,3-c),(3-d,3-c,3-b,3-a)}
    shapes=[(0,3,0,3),(0,3,0,2),(0,3,0,1),(0,3,1,2),(0,2,1,3)]
    possible={(a,b,c,d) for a,b,c,d in product(range(4),repeat=4)
              if min(a,c)==0 and max(b,d)==3 and max(a,c)<min(b,d)}
    assert set.union(*(orbit(t) for t in shapes))==possible
    assert len({min(orbit(t)) for t in shapes})==len(shapes)
    words=[boundary(*t) for t in shapes]
    poses=[read(word) for word in words]
    assert poses==[(6,5,3),(5,4,1),(6,2,4),(4,1,5),(1,5,4)]
    assert all(len(word)==10 for word in words)
    print('Ten-step boundaries in a 3 by 2 box:',list(zip(words,poses)))
    center=[read(word) for word in ['ES','EESW','SSEN','SE']]
    assert center==[(4,1,5),(5,3,6),(4,6,2),(5,4,1)]
    assert read('ESWN')==(5,3,6)
    print('Center poses from north, east, south and west:',center)
    if not draw:
        return
    out=[r'\documentclass[border=1pt]{standalone}',r'\usepackage[T1]{fontenc}',
         r'\usepackage{lmodern,tikz}',r'\usetikzlibrary{arrows.meta}',
         r'\definecolor{ink}{HTML}{153B57}',r'\definecolor{route}{HTML}{AE4209}',
         r'\begin{document}',r'\begin{tikzpicture}[x=15pt,y=-15pt,line cap=round,line join=round]']
    for k,((a,b,c,d),word,pose) in enumerate(zip(shapes,words,poses)):
        out.append(r'\begin{scope}[xshift=%dpt]'%(84*k))
        for y,(low,high) in enumerate(((a,b),(c,d))):
            for x in range(low,high):
                out.append(r'\filldraw[fill=ink!7,draw=ink!32,line width=.42pt] (%s,%s) rectangle ++(1,1);'%(x,y))
        out.append(r'\draw[ink,line width=1.4pt] (0,0)--(%d,0)--(%d,1)--(%d,1)--(%d,2)--(%d,2)--(%d,1)--(%d,1)--cycle;'%(b,b,d,d,c,c,a))
        out.append(r'\fill[route] (0,0) circle (2.45pt);')
        out.append(r'\draw[route,line width=1.45pt,-{Stealth[length=4.7pt]}] (0,0)--(1.35,0);')
        out.append(r'\node[text=ink] at (1.5,2.78) {\texttt{%s}};'%word)
        out.append(r'\node at (1.5,3.67) {\((%d,%d,%d)\)};'%pose)
        out.append(r'\end{scope}')
    out.extend([r'\end{tikzpicture}',r'\end{document}'])
    Path(__file__).with_name('perimeters.tex').write_text('\n'.join(out)+'\n')

def small_cycles():
    total,good = Counter(),Counter()
    def search(v,p,seen):
        n=len(seen)
        for d in range(4):
            u=advance(v,d)
            if u==(0,0) and n>=4:
                total[n]+=1
                if move(p,d)==origin:
                    good[n]+=1
                    xs,ys=zip(*seen)
                    left,right=min(xs),max(xs)
                    top,bottom=min(ys),max(ys)
                    assert (n,sorted((right-left,bottom-top))) in ((8,[2,2]),(10,[1,4]))
                    assert seen=={(x,y) for x in range(left,right+1) for y in range(top,bottom+1)
                                  if x in (left,right) or y in (top,bottom)}
            elif u not in seen and n+abs(u[0])+abs(u[1])<=10:
                search(u,move(p,d),seen|{u})
    search((0,0),origin,{(0,0)})
    assert total=={4:8,6:24,8:112,10:560} and good=={8:16,10:40}
    print('Rooted oriented short cycles:',sorted(total.items()),
          'restoring the pose:',sorted(good.items()))

def check_faces(adj,w,h):
    directed = {(v,d) for v,ds in adj.items() for d in ds}
    m = len(directed)//2
    r = m-w*h+1
    lengths = []
    exterior=[]
    bounded=[]
    while directed:
        start = v,d = next(iter(directed))
        k = area = 0
        while True:
            directed.remove((v,d))
            u = advance(v,d)
            area += v[0]*u[1]-u[0]*v[1]
            v = u
            # Take the first available direction after the reverse edge.
            d = next((d+j)%4 for j in (3,4,5,6) if (d+j)%4 in adj[v])
            k += 1
            if (v,d)==start:
                break
        lengths.append(k)
        (bounded if area<0 else exterior).append(k)
    assert len(lengths)==r+1 and sum(lengths)==2*m
    # South increases downwards. The exterior has signed area zero for a tree.
    assert len(exterior)==1 and exterior[0]>=2*(w+h-2)
    assert len(bounded)==r and all(n>=10 for n in bounded)
    assert 2*m>=10*r+2*(w+h-2) and 4*r<=(w-1)*(h-1)
    return r

def box(w,h):
    V = set(product(range(w),range(h)))
    degrees = Counter()
    def paths(v,p):
        if len(p)==w*h:
            adj={a:{d for d in range(4) if p.get(advance(a,d))==move(b,d)}
                 for a,b in p.items()}
            degrees[check_faces(adj,w,h)] += 1
            return
        for d in range(4):
            u=advance(v,d)
            if u in V and u not in p:
                p[u]=move(p[v],d)
                paths(u,p)
                del p[u]
    for s in V:
        paths(s,{s:origin})
    assert degrees
    print('Board',w,h,'oriented paths',sum(degrees.values()),
          'maximum cycle rank',max(degrees),'bound',(w-1)*(h-1)//4)

if __name__=='__main__':
    small_cycles()
    short_shapes('--tex' in sys.argv)
    for w,h in ((5,1),(5,2),(4,3),(4,4),(5,4)):
        box(w,h)
