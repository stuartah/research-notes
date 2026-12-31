"""Check a full-width layout against six-face physical traces.
The 2 by 2 instance compares every output label, without storing a full square.
The larger instance compares all switch settings by composing traced pieces.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from collections import defaultdict
from functools import lru_cache
from itertools import product
from hashlib import sha256
import whole_count as phys
from mesh import plan,final_bands,chain,side
from mesh_labels import rows
from check_mesh import rule,trace,ring

@lru_cache(None)
def physical(a,g):
    # Port numbers increase left to right, first top, then bottom.
    if g in (0,1):z,w=phys.switch(a,g)
    elif g=='frame':z,w=phys.F,phys.FE
    elif g=='bottom':z,w=phys.C,phys.CE
    else:
        rx,ry=g in 'BD',g in 'CD'
        def tr(x,y):return (5-x if rx else x,16-y if ry else y)
        base=(1,3 if ry else 4,5 if rx else 2,4 if ry else 3,2 if rx else 5,6)
        x,y=tr(0,0);rename=dict(zip(base,phys.bg(a+x,y)))
        z={tr(*v):rename[d]for v,d in phys.J.items()}
        w={(tr(*v),tr(*u))for v,u in phys.JE}
    H=1+max(y for x,y in z);W=1+max(x for x,y in z)
    assert W*H==len(z)
    ports={(x,0):x for x in range(2 if g=='frame' else W)}
    if g!='bottom':ports.update({(x,H-1):W+x for x in range(W)})
    adj=defaultdict(list)
    for v,u in w:adj[u].append(v);adj[v].append(u)
    assert all(len(adj[v])==2-int(v in ports)for v in z)
    used=set();pairs=set()
    for v in sorted(ports,reverse=True,key=lambda t:t[1]):
        if v in used:continue
        s=v;last=None;p=phys.bg(a+v[0],v[1])
        while True:
            assert v not in used and p[0]==z[v]
            used.add(v)
            if v!=s and v in ports:break
            u,=[u for u in adj[v]if u!=last]
            p=phys.roll(p,(u[0]-v[0],u[1]-v[1]))
            last,v=v,u
        if g=='frame' and v[1]==0:
            if v[0]==0:assert p==phys.A
        else:assert p==phys.bg(a+v[0],v[1])
        pairs.add(tuple(sorted((ports[s],ports[v]))))
    assert used==set(z)
    if g=='frame':assert pairs=={(0,6),(1,7),(8,9),(10,11)}
    elif g=='bottom':assert pairs=={(0,1),(2,3)}
    else:
        k,edges=rule[g]
        assert k==W and pairs=={tuple(sorted(e))for e in edges}
    return [''.join(str(z[x,y])for x in range(W))for y in range(H)]

def compare(n,b,allbands,path):
    h=sha256()
    bg=[''.join(str(phys.bg(x,y)[0]) for x in range(4))*(n//4) for y in range(4)]
    for y,out in enumerate(rows(n,b,path)):
        t=bg[y%4]
        if y<9 and path:t=physical(0,'frame')[y]+t[6:]
        elif y>=n-4:t=physical(0,'bottom')[y+4-n]*(n//4)
        elif y>=12:
            band,j=divmod(y-12,20)
            if j<17 and band<len(allbands):
                chunks=[];stop=0
                for x,g in sorted(allbands[band]):
                    s=physical(x%4,g)[j]
                    assert x>=stop and x+len(s)<=n
                    chunks.extend([t[stop:x],s]);stop=x+len(s)
                chunks.append(t[stop:]);t=''.join(chunks)
        assert len(out)==n and out==t,(path,y)
        h.update(out.encode('ascii'))
    assert y==n-1
    print('Path' if path else 'Cycle','side',n,'labels checked',n*n,'SHA-256',h.hexdigest(),flush=True)
def check():
    for a in range(4):
        for g in ('A','B','C','D',0,1):physical(a,g)
        assert physical(a,0)==physical(a,1)
        assert phys.roll(phys.bg(a,0),phys.E)==phys.bg(a+1,0)
        for y in range(4):assert phys.roll(phys.bg(a,y),phys.S)==phys.bg(a,y+1)
    n,b=plan(*ring(2,2))
    ab=b+final_bands(n)
    assert n==15720 and len(ab)==785
    assert trace(n,[op for band in ab for op in band],{},{},True)==({},1)
    for path in (False,True):compare(n,b,ab,path)
    # Larger instance: validation at the level of the traced physical pieces.
    # Use the exact port pairings rather than materializing the entire square.
    V,E=chain(1);n,b=plan(V,E)
    ops=[op for band in b for op in band]
    S=sorted(g for a,g in ops if isinstance(g,tuple))
    exits={v:[q for p,q in E if p==v]for v in V}
    assert len(S)==len(set(S))==4 and set(S)=={v for v in V if len(exits[v])==2}
    for v in S:
        start,=[u for u,q in E if q==v]
        exits[v].sort(key=lambda q:(side(v,q)-side(v,start))%4,reverse=True)
    good=0;end=[op for band in final_bands(n)for op in band]
    for bits in product(range(2),repeat=len(S)):
        sel=dict(zip(S,bits));v=min(V);seen=set()
        while v not in seen:seen.add(v);v=exits[v][sel.get(v,0)]
        tour=(v==min(V)and seen==V)
        # trace() composes the pairings checked above from the actual cells.
        # Closing the frame virtually accounts for the path case too.
        matching,circles=trace(n,ops+end,sel,{},True)
        assert not matching and tour==(circles==1)
        good+=int(tour)
    assert good==2
    print('First lower-bound graph, side',n,'all 16 settings at full width, two tours.')
if __name__=='__main__':check()

