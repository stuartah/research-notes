"""Mesh compiler. Sides N,E,S,W. Coordinates (row,column).
Band entries (lane,kind). A,B,C,D represent J,J^h,J^v,J^hv.
A vertex tuple as kind indicates its unique switch.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from math import isqrt
K=40
DIR=((-1,0),(0,1),(1,0),(0,-1))
def side(p,q):return DIR.index((q[0]-p[0],q[1]-p[1]))
def ports(d):return list(range(4*d,4*d+4))
def sides(s):return [i for i in range(4) if s[i]!='.']
def local(s,cut=False):
    """Contacts 0..15 clockwise from NW. Switch pins 16..25.
    i/o for incoming/outgoing. * for a passive wire.
    """
    M={}
    def pair(a,b):
        assert a!=b and a not in M and b not in M
        M[a]=b;M[b]=a
    def disk(P):
        for i in range(0,len(P),2):pair(P[i-1],P[i])
    if '*' in s:
        a,b=sides(s)
        for x,y in zip(ports(a),reversed(ports(b))):pair(x,y)
        return M
    if s=='....':return M
    assert len(sides(s)) in (2,3)
    def group(c,t):
        a=s.index(t)
        return [(a+i)%4 for i in range(1,4) if s[(a+i)%4]==c]
    inc=group('i','o');out=group('o','i')
    primary=[];copy=[]
    for i,d in enumerate(inc):
        q=ports(d)
        primary+=q[:2] if i==0 else q[2:]
        copy+=q[2:] if i==0 else q[:2]
    disk(copy)
    ext=sum((ports(d) for d in out),[])
    if len(out)==1:
        if cut:disk(primary);disk(ext)
        else:disk(primary+ext)
    else:
        for k,p in enumerate(ext):pair(p,16+(k+6)%10)
        if cut:disk(primary);pair(20,21)
        else:pair(primary[0],20);pair(primary[1],21)
    return M

def cell(shape,cut=False,tag='S'):
    """Make a list program. Indices refer to exposed ends."""
    mates=local(shape,cut)
    def group(d):return ports(d) if shape[d]!='.' else []
    active=group(3)+group(0)+group(1)
    top=len(active);bottom=group(2)[::-1]
    seq=[('b',top+i) for i in range(len(bottom))]
    active+=bottom[::-1]
    if 19 in mates:
        e=mates[19];j=active.index(e)+1
        for i in range(6):seq.append(('b',j+i))
        seq.append(('s',j+6,tag))
        seq.append(('d',j))
        active[j:j]=[16+(3-i)%10 for i in range(10)]
        assert mates[active[j-1]]==active[j]
        seq.append(('d',j-1));del active[j-1:j+1]
    while active:
        i=next(k for k in range(len(active)-1) if mates[active[k]]==active[k+1])
        seq.append(('d',i));del active[i:i+2]
    return top,seq,len(bottom)
def slide(x,k,wire_right):
    """Move one wire across k spare cups, preserving the cups."""
    assert k in (3,4)
    moves=[(0,'A'),(0,'A'),(0,'D')]+([(2,'D')] if k==4 else [])
    for j,m in moves:
        if not wire_right:j,m=2*k-5-j,{'A':'B','D':'C'}[m]
        yield (x+j,m)
def groups(g):
    assert g>=6
    b=g%3
    assert g>=4*b
    return [4]*b+[3]*((g-4*b)//3)
def carry(i,p,g,wire_right):
    """Exchange p consecutive wires and g cups, starting at i."""
    for k in groups(g):
        a=i if wire_right else i+2*(g-k)
        for j in (reversed(range(p)) if wire_right else range(p)):
            yield from slide(a+j,k,wire_right)
        if wire_right:i+=2*k
        g-=k
def compile_list(n,seq,width=K):
    ops=[];peak=n
    for op,i,*tag in seq:
        if op=='b':
            assert 0<=i<=n and n+8<=width
            for j in reversed(range(i,n)):ops.extend(slide(j,4,True))
            for j in range(i+2,n+2):ops.extend(slide(j,3,False))
            n+=2
        elif op=='d':
            assert 0<=i<=n-2 and n+6<=width
            for j in reversed(range(i+2,n)):ops.extend(slide(j,3,True))
            ops.append((i,'C'))
            for j in range(i,n-2):ops.extend(slide(j,4,False))
            n-=2
        else:
            assert op=='s' and 0<=i<=n-5
            ops.append((i,tag[0]))
        peak=max(peak,n)
    assert all(0<=i and i+(6 if m in ('A','B','C','D') else 5)<=width for i,m in ops)
    return n,ops,peak
def seam(a,b):
    """Insert four nested pairs across the boundary of two blocks."""
    assert a in (0,4,8) and b in (0,4,8)
    g=(K-a)//2
    ops=list(carry(a,b,g,False))
    n,t,_=compile_list(a+b,[('b',a+i)for i in range(4)],2*K)
    assert n==a+b+8
    ops.extend(t)
    ops.extend(carry(a+4,b+4,g-2,True))
    assert all(0<=x and x+6<=K+12 for x,_ in ops)
    return ops

def fold(vertices,arcs,span=None):
    """Orient the bounding box horizontally, then turn alternate slabs by pi."""
    vertices=set(vertices);arcs=set(arcs)
    lo=min(y for y,x in vertices);left=min(x for y,x in vertices)
    H=max(y for y,x in vertices)-lo+1;W=max(x for y,x in vertices)-left+1
    h,w=sorted((H,W))
    # Fit at most floor(limit/h) slabs within the row budget. A given
    # span overrides the default only in the geometry stress tests.
    limit=isqrt(h*w-1)+1
    slabs=limit//h
    L=span if span is not None else (w+slabs-1)//slabs
    if span is None:
        assert L<=2*limit and h*((w+L-1)//L)<=limit
    assert L>=1
    def pos(v):
        y,x=v[0]-lo,v[1]-left
        if H>W:y,x=x,H-1-y
        r,x=divmod(x,L)
        if r%2:y,x=h-1-y,L-1-x
        return (r*h+y,h+x)
    q={v:pos(v) for v in vertices}
    name={p:v for v,p in q.items()}
    assert len(q)==len(name)
    mesh={p:['.']*4 for p in name}
    def edge(p,d,c):
        assert mesh[p][d]=='.'
        mesh[p][d]=c
    for v,u in sorted(arcs):
        side(v,u)
        p,b=q[v],q[u]
        path=[p]
        if p[0]//h!=b[0]//h:
            i,j=sorted([p[0],b[0]])
            assert j//h==i//h+1 and i%h+j%h==h-1 and p[1]==b[1]
            s=1 if (i//h)%2==0 else -1
            x=p[1];a=x+s*(h-i%h)
            path+=[(p[0],t)for t in range(x+s,a+s,s)]
            d=1 if b[0]>p[0] else -1
            path+=[(t,a)for t in range(p[0]+d,b[0]+d,d)]
            path+=[(b[0],t)for t in range(a-s,x,-s)]
            for v0 in path[1:]:
                assert v0 not in mesh
                mesh[v0]=['.']*4
        path.append(b)
        for p0,p1 in zip(path,path[1:]):
            d=side(p0,p1)
            edge(p0,d,'o' if p0==p else '*')
            edge(p1,d^2,'i' if p1==b else '*')
    assert all(0<=i<h*((w+L-1)//L) and 0<=j<L+2*h for i,j in mesh)
    return {p:''.join(s) for p,s in mesh.items()},name,(h*((w+L-1)//L),L+2*h)
def combine(jobs):
    """Pack disjoint programs into synchronous bands."""
    block=[]
    for offset,ops in jobs:
        while len(block)<len(ops):block.append([])
        for row,(x,g) in enumerate(ops):block[row].append((offset+x,g))
    return block
def final_bands(w):
    assert w%8==0 and w>=16
    out=[]
    for r in (0,8):
        jobs=[(i+1,list(slide(0,3,True)))for i in range(r,w,16)]
        out.extend(combine(jobs))
    for r in (0,8):out.append([(j,'C') for j in range(r+7,w-1,16)])
    assert len(out)==8
    return out
def compile_mesh(vertices,arcs,cut=None,span=None):
    """Core case. Every vertex has positive in- and outdegree."""
    if cut is None:cut=min(vertices)
    mesh,name,(r,c)=fold(vertices,arcs,span)
    last=max(mesh)
    programs=[]
    state=[0]*c
    for y in range(r):
        line=[mesh.get((y,j),'....')for j in range(c)]
        assert all(x==(0 if s[0]=='.' else 4)for s,x in zip(line,state))
        before=len(programs)
        # Two seam batches. A seam reaches only 12 lanes into the
        # second block. Separate programs have at least 28 idle lanes.
        for b in range(2):
            jobs=[]
            for j in range(b,c-1,2):
                assert (line[j][1]=='.')==(line[j+1][3]=='.')
                if line[j][1]=='.':continue
                ops=seam(state[j],state[j+1])
                assert len(ops)<=(378 if b==0 else 642)
                jobs.append((K*j,ops))
                state[j]+=4;state[j+1]+=4
            programs+=combine(jobs)
        # Only the first 34 of 40 lanes can be used. One batch suffices.
        jobs=[]
        for j in range(c):
            v=name.get((y,j))
            t,seq,d=cell(line[j],v==cut,v)
            assert t==state[j]
            if (y,j)==last:
                assert d==0 and seq[-1]==('d',0)
                seq.pop();d=2
            n,ops,peak=compile_list(t,seq)
            assert n==d and peak<=28 and len(ops)<=1924
            assert all(0<=x and x+(5 if isinstance(g,tuple) else 6)<=34 for x,g in ops)
            state[j]=d
            jobs.append((K*j,ops))
        programs+=combine(jobs)
        assert len(programs)-before<=2944
        if y==last[0]:break
    assert state[last[1]]==2 and sum(state)==2
    return K*c,programs
def small(success):
    seq=[('b',0)] if success else [('b',0),('d',0),('b',0)]
    n,ops,_=compile_list(0,seq)
    assert n==2
    return K,[[op] for op in ops]
def plan(vertices,arcs,cut=None):
    """Square layout. The last eight bands are returned implicitly."""
    vertices=set(vertices);arcs=set(arcs)
    nbr={v:set() for v in vertices}
    for v,u in arcs:
        side(v,u);assert (u,v) not in arcs
        nbr[v].add(u);nbr[u].add(v)
    assert all(len(a)<=3 for a in nbr.values())
    seen=set();q=[min(vertices)] if vertices else []
    for v in q:
        if v not in seen:seen.add(v);q.extend(nbr[v])
    if not vertices or seen!=vertices or {u for u,v in arcs}!=vertices or {v for u,v in arcs}!=vertices:
        w,b=small(False)
    else:w,b=compile_mesh(vertices,arcs,cut)
    n=max(w,8*((176+20*len(b)+7)//8))
    if vertices:
        h=max(y for y,x in vertices)-min(y for y,x in vertices)+1
        width=max(x for y,x in vertices)-min(x for y,x in vertices)+1
        assert n<=58880*(isqrt(h*width-1)+1)+176
    return n,b

def chain(k):
    """Oriented, induced six-row family in the lower bound."""
    assert k>=1
    words=('SSSWWWNNEENWW','WWSEESSWWWNNN')
    def walk(v,w):
        a=[v]
        for t in w:
            dy,dx=DIR['NESW'.index(t)]
            y,x=a[-1];a.append((y+dy,x+dx))
        return a
    V=set();E=set()
    def add(p):V.update(p);E.update(zip(p,p[1:]))
    for i in range(k):
        p,q=[walk((0,6*i+3),z)for z in words]
        assert p[-1]==q[-1]==(0,6*i)
        assert set(p)==set(q) and len(set(q))==len(p)==len(q)==14
        add(p);add(q)
        if i:add(walk((0,6*i),'WWW'))
    add(walk((0,0),'NN'+'E'*(6*k-3)+'SS'))
    assert len(V)==22*k-2
    for y,x in V:
        degree=0
        for dy,dx in DIR:
            v=(y,x);u=(y+dy,x+dx)
            if u not in V:continue
            degree+=1
            assert ((v,u) in E)!=((u,v) in E)
        assert 2<=degree<=3
    return V,E
if __name__=='__main__':
    for k in (1,2,4,8):
        V,E=chain(k)
        w,b=plan(V,E)
        print(k,'blocks',len(V),'vertices',len(E),'arcs',w,'side',len(b)+8,'total bands')

