"""Checks for the separate small-area construction, using abstract incidence.
No manuscript verifier imported. Python 3.10+.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from itertools import product, combinations
from collections import Counter
from mesh import *
A=[(0,1),(4,5),(2,10),(3,11),(6,9),(7,8)]
def X(i):return i//6*6+5-i%6
def Y(i):return (i+6)%12
def Z(i):return Y(X(i))
def I(i):return i
rule={g:(6,[(f(i),f(j))for i,j in A])for g,f in zip('ABCD',[I,X,Y,Z])}
rule[0]=(5,[(0,9),(1,2),(3,4),(5,6),(7,8)])
rule[1]=(5,[(4,5),(0,1),(2,3),(6,7),(8,9)])
def trace(w,ops,choices,inputs,cap=False):
    # Initially the named inputs are free and every other lane is paired.
    other={i:v for i,v in inputs.items()}
    for v in inputs.values():assert v<0
    for i in range(w):
        if i not in other:
            assert (i^1)not in inputs
            other[i]=i^1
    for i,v in inputs.items():other[v]=i
    rings=0
    for i,g in ops:
        k,edges=rule[g if g in rule else choices[g]]
        assert 0<=i<=w-k
        def end(p):return i+p if p<k else w+p-k
        # Extend lower legs by distinct new boundary vertices, then splice.
        for a in range(k):other[w+a]=w+k+a;other[w+k+a]=w+a
        for a,b in edges:
            x,y=end(a),end(b)
            u,v=other.pop(x),other.pop(y)
            if u==y:rings+=1
            else:other[u]=v;other[v]=u
        for j in range(k):
            mate=other.pop(w+k+j)
            other[i+j]=mate;other[mate]=i+j
    if cap:
        for i in range(0,w,2):
            u,v=other.pop(i),other.pop(i+1)
            if u==i+1:rings+=1
            else:other[u]=v;other[v]=u
    return other,rings
def celltests():
    q=0;peak=maxops=0
    shapes=[''.join(s) for s in product('.io',repeat=4)
            if 2<=len(sides(s))<=3 and 'i' in s and 'o' in s]
    shapes+=[''.join(s) for s in product('.*',repeat=4) if s.count('*')==2]
    shapes+=['....']
    for shape in shapes:
        for cut in ([0,1]if 'i'in shape else [0]):
            t,seq,d=cell(shape,cut)
            out,ops,p=compile_list(t,seq)
            peak=max(peak,p);maxops=max(maxops,len(ops))
            assert out==d
            if not d and seq:
                assert seq[-1]==('d',0)
                assert compile_list(t,seq[:-1])[0]==2
            for b in range(2 if shape.count('o')==2 else 1):
                exterior=local(shape,cut)
                if 16 in exterior:
                    pinpairs=[(0,5),(1,2),(3,4),(6,7),(8,9)]if not b else [(4,9),(0,1),(2,3),(5,6),(7,8)]
                    for x,y in pinpairs:
                        u,v=exterior.pop(16+x),exterior.pop(16+y)
                        assert u!=16+y
                        exterior[u]=v;exterior[v]=u
                inputs=sum([ports(i) for i in (3,0,1)if shape[i]!='.'],[])
                outputs=ports(2)[::-1] if d else []
                name={v:-j-1 for j,v in enumerate(inputs)}
                name.update({v:j for j,v in enumerate(outputs)})
                expected={name[x]:name[y] for x,y in exterior.items()}
                expected.update({i:i^1 for i in range(d,K)})
                actual,r=trace(K,ops,{'S':b},{i:-1-i for i in range(t)})
                assert r==0 and actual==expected,(shape,cut,b)
                q+=1
    print('Cell cases',q,'maximum active ends',peak,'maximum operations',maxops)
    assert peak<=28 and maxops<=1924
    for a,b in product([0,4,8],repeat=2):
        inputs={j:-1-j for j in list(range(a))+list(range(K,K+b))}
        ops=seam(a,b)
        actual,r=trace(2*K,ops,{},inputs)
        assert r==0
        for j in range(2*K):
            expected=(-1-j if j<a else K+3-(j-a) if j<a+4
                      else j^1 if j<K else a+3-(j-K) if j<K+4
                      else 3-j if j<K+4+b else j^1)
            assert actual[j]==expected,(a,b,j,actual[j],expected)
        assert len(ops)<=642
    print('Nine horizontal seam cases verified')
    for gap in range(0,16*K,8):
        w=16*K;ops=[op for z in final_bands(w) for op in z]
        actual,r=trace(w,ops,{}, {gap:-1,gap+1:-2},True)
        assert actual=={-1:-2,-2:-1} and r==0
    print('All 80 final gaps checked at width 640')

def direct(V,E,cut,bits):
    """Compute K directly from original vertices and chosen successors."""
    nxt={}
    for v in V:
        targets=[w for x,w in E if x==v]
        if len(targets)==2:
            u,=[x for x,w in E if w==v]
            targets.sort(key=lambda w:(side(v,w)-side(v,u))%4)
            nxt[v]=targets[1-bits[v]]
        else:nxt[v],=targets
    nodes={(v,t) for v in V for t in range(4)}-{(cut,3)}
    nbr={v:set() for v in nodes}
    def link(p,q):nbr[p].add(q);nbr[q].add(p)
    for v,w in nxt.items():
        link((v,1),(w,0));link((v,1),(w,2))
        if v!=cut:link((v,0),(v,1));link((v,0),(v,3))
    c=0
    while nodes:
        c+=1;todo=[nodes.pop()]
        for u in todo:
            for v in nbr[u]&nodes:todo.append(v);nodes.remove(v)
    seen=set();u=cut
    while u not in seen:seen.add(u);u=nxt[u]
    assert (c==1)==(u==cut and seen==V)
    return 2*c-1
def exam(V,E,cut,stats,span=None,allbits=True,full=False):
    w,rows=compile_mesh(V,E,cut,span)
    sel=sorted(v for v in V if sum(x==v for x,y in E)==2)
    if full:
        n,b=plan(V,E,cut)
        assert rows==b and n%8==0 and n>=176+20*len(rows)
        w=n
    if not span:
        h=max(i for i,j in V)-min(i for i,j in V)+1
        z=max(j for i,j in V)-min(j for i,j in V)+1
        L=isqrt(h*z-1)+1
        assert len(rows)<=2944*L and max(20*len(rows)+176,w)<=58880*L+176
    ops=[]
    for row in rows+final_bands(w):
        intervals=sorted((j,j+(5 if isinstance(g,tuple) else 6)) for j,g in row)
        assert all(y-u>=6 for (_,u),(y,_) in zip(intervals,intervals[1:]))
        ops+=row
    assert sorted(g for i,g in ops if type(g)==tuple)==sel
    stats['layouts']+=1
    opts=product((0,1),repeat=len(sel))if allbits else [(q,)*len(sel)for q in range(2)]
    good=0
    for b in opts:
        bits=dict(zip(sel,b))
        rem,c=trace(w,ops,bits,{},True)
        assert not rem and c==direct(V,E,cut,bits),(V,E,cut,bits,c)
        good+=int(c==1)
        stats['settings']+=1
    stats['tours']+=good
    return good
def ring(h,w):
    v=[(0,i)for i in range(w)]+[(i,w-1)for i in range(1,h)]
    v+=[(h-1,i)for i in reversed(range(w-1))]+[(i,0)for i in reversed(range(1,h-1))]
    return set(v),set(zip(v,v[1:]+v[:1]))
def cube():
    # Two 2-by-2 squares of sources and sinks plus bent directed paths.
    V=set(product(range(2),range(4)));E=set()
    for d in (0,2):
        for x in (d,d+1):
            for y in (0,1):
                if (x+y)%2:
                    E.update([((y,x),(1-y,x)),((y,x),(y,2*d+1-x))])
    for y,z in [(0,-2),(1,3)]:
        for r in [[(y,0),(3*y-1,0),(z,0),(z,1),(z,2),(z,3),(3*y-1,3),(y,3)],[(y,1),(y,2)]]:
            if sum(r[0])%2:r.reverse()
            V.update(r);E.update(zip(r,r[1:]))
    assert len(V)==20
    return V,E
def chain_check():
    # Count tours directly by path enumeration on the two path words' union.
    for k in range(1,7):
        V,E=chain(k)
        assert max(y for y,x in V)-min(y for y,x in V)+1==6
        assert max(x for y,x in V)-min(x for y,x in V)+1==6*k-2
        out={v:set()for v in V}
        for v,u in E:out[v].add(u)
        start=min(V)
        def count(v,unseen):
            if not unseen:return int(start in out[v])
            return sum(count(u,unseen-{u}) for u in out[v]&unseen)
        assert count(start,V-{start})==2**k
    print('Induced six-row grids, 1 to 6 blocks, exact tour counts 2,4,8,16,32,64')

def main():
    chain_check()
    celltests()
    for h,w in [(2,2),(2,3),(3,2),(2,4)]:
        stats=Counter();V=set(product(range(h),range(w)))
        ed=[(v,u)for v,u in combinations(sorted(V),2) if sum(abs(x-y)for x,y in zip(v,u))==1]
        for b in product((0,1),repeat=len(ed)):
            E={(y,x)if a else (x,y) for a,(x,y)in zip(b,ed)}
            if {x for x,y in E}!=V or {y for x,y in E}!=V:continue
            for cut in sorted(V):exam(V,E,cut,stats)
        print((h,w),dict(stats),flush=True)
    stats=Counter()
    for h,w in [(3,11),(11,3),(3,15),(5,24),(4,7),(8,8)]:
        V,E=ring(h,w)
        for span in [None,1,3]:
            assert exam(V,E,max(V),stats,span)==1
    print('Perimeter tests including forced folds',dict(stats),flush=True)
    stats=Counter();V,E=cube()
    for cut in [min(V),max(V),(1,1)]:
        for span in [None,2]:
            assert exam(V,E,cut,stats,span)==2
    print('Two-tour example',dict(stats),flush=True)
    stats=Counter();V,E=ring(2,2)
    assert exam(V,E,min(V),stats,full=True)==1
    print('Exact full-width closing scan, side',plan(V,E)[0],dict(stats))
    for k in (1,2):
        w,rows=small(k==1)
        assert trace(w,[op for row in rows+final_bands(w) for op in row],{}, {},True)==({},k)
    print('One- and two-circle fixed cases verified')
if __name__=='__main__':main()
