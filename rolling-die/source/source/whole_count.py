"""Exact global counts on the two 400 x 400 boards in Proposition 8.

Run python3 whole_count.py with assertions enabled. Standard library only.

The template digits and traces below come from the printed drawings. They give
one edge set B of the required degrees. In the counting stage we forget every
port and separator. We use only the complete grid, labels and one feasible B.

Orient edges of B from black to white and every other color-allowed edge in the
opposite direction. Another edge set gives the same degrees exactly when the
edges toggled from B form a balanced subgraph of this directed graph. Such a
subgraph splits into directed cycles, all inside strongly connected components.
Enumerate every balanced subset inside each nontrivial component. Discard
choices when they demonstrably close a proper circuit. Contract fixed paths
and count connected completions by dynamic programming on endpoint pairings.
"""
from collections import Counter, defaultdict
import math

# Coordinates in this file are (column, row).
N, E, S, W = (0,-1), (1,0), (0,1), (-1,0)
A = (1,4,2,3,5,6)       # top, north, east, south, west, bottom
PERM = {N:(3,0,2,5,4,1), E:(4,1,0,3,5,2),
        S:(1,5,2,0,4,3), W:(2,1,5,3,0,4)}


def roll(p, direction):
    return tuple(p[i] for i in PERM[direction])


def bg(x, y, p=A):
    for _ in range(x%4):
        p = roll(p, E)
    for _ in range(y%4):
        p = roll(p, S)
    return p


def edge(a, b):
    return (a,b) if a < b else (b,a)


def fixed(rows, paths):
    values = {(x,y):int(d) for y,row in enumerate(rows.split())
              for x,d in enumerate(row)}
    seen = set()
    edges = set()
    for x,y,word in paths:
        assert (x,y) not in seen
        seen.add((x,y))
        for direction in word:
            u,v = dict(zip('NESW',(N,E,S,W)))[direction]
            q = x+u,y+v
            assert q not in seen
            edges.add(edge((x,y), q))
            x,y = q
            seen.add(q)
    assert seen == set(values)
    return values,edges


J, JE = fixed('156215 354413 164455 455664 613322 322113 164112 453533 '
              '626665 444244 151112 331533 622215 456444 666562 323333 156215',
              [(0,0,'E'), (4,0,'E'), (0,16,'NNNESSENESS'), (1,16,'E'),
               (2,0,'SWWSSSSSSEESSSWNNWSSSSENESSENESSSS'),
               (3,0,'SEESSSSWNNNWSSSWNNNWSSSSEESSSSSENNNNNESSSSSSSSSS')])
F, FE = fixed('166215 454464 611222 322113 164455 446314 626512 336413 156215',
              [(0,8,'NNNNNNNN'), (1,8,'NEEEENWWWWNEEEENNNNNWWWSSENESSSWNWSWNNNN'),
               (2,8,'E'), (4,8,'E')])
C, CE = fixed('1562 6444 5515 1463', [(0,0,'E'), (2,0,'SSWNWSSEEENNN')])


def switch(a, bit):
    labels = {}
    wires = {((x,y),(x,y+1)) for x in range(5) for y in range(16) if y%5}
    for k in range(4):
        y = 5*k
        for x in range(5):
            labels[x,y] = bg(x,0,bg(a,k))[0]
            for r in range(1,5 if k<3 else 2):
                labels[x,y+r] = bg(0,r-1,bg(x,0,bg(a,k+1)))[0]
        side = (bit+k)%2
        wires.add(((4*side,y),(4*side,y+1)))
        for x in (1-side,3-side):
            for r in (y,y+1):
                wires.add(((x,r),(x+1,r)))
    return labels,wires


def make(n, path, bit):
    # Row-major cell indices in the global grid.
    labels = [bg(i%n,i//n)[0] for i in range(n*n)]
    wires = {(i,i+n) for i in range(n*n-n)}
    wires.update((x,x+1) for x in range(0,n,2))

    def overlay(values, links, transform):
        def idx(q):
            x,y = transform(*q)
            assert 0 <= x < n and 0 <= y < n
            return x+n*y
        for x,y in values:
            i = idx((x,y))
            labels[i] = values[x,y]
            for j in ((x+1,y),(x,y+1)):
                if j in values:
                    wires.discard(edge(i,idx(j)))
        for u,v in links:
            wires.add(edge(idx(u),idx(v)))

    def put(a,b,g):
        if g == 'S':
            overlay(*switch(a,bit), lambda x,y:(a+x,b+y))
            return
        # A, B, C, D are J and its h, v and hv reflections.
        rx,ry = g in 'BD',g in 'CD'
        def tr(x,y):
            return a+(5-x if rx else x),b+(16-y if ry else y)
        base = (1,3 if ry else 4,5 if rx else 2,4 if ry else 3,2 if rx else 5,6)
        rename = dict(zip(base,bg(*tr(0,0))))
        overlay({u:rename[d] for u,d in J.items()}, JE, tr)

    if path:
        overlay(F, FE, lambda x,y:(x,y))
    for r,(a,g) in enumerate(zip([1,3,2,0,2]*2,'ABSCD'*2)):
        for x in range(0,n,10):
            put(x+a,12+20*r,g)
    for x in range(0,n,8):
        for i,g in enumerate('AAD'):
            put(x+1,212+20*(i+3*((x//8)%2)),g)
    for x in range(7,n-1,8):
        put(x,332+20*((x//8)%2),'C')
    for a in range(0,n,4):
        overlay(C, CE, lambda x,y:(a+x,n-4+y))
    return labels,wires


def trace(n, labels, B, path):
    # Check the poses and all incident direction counts on individual lines.
    dx = {-n:N, 1:E, n:S, -1:W}
    adj = [[] for _ in labels]
    for a,b in B:
        adj[a].append(b)
        adj[b].append(a)
    poses = [None]*len(labels)
    current,prev,z = 0,None,A
    while poses[current] is None:
        assert labels[current] == z[0]
        poses[current] = z
        choices = [q for q in adj[current] if q != prev]
        if not choices:
            break
        nxt = min(choices)
        z = roll(z,dx[nxt-current])
        prev,current = current,nxt
    if path:
        assert current == 1
    else:
        assert current == 0 and z == A
    assert all(poses)
    counts = Counter()
    for v,row in enumerate(adj):
        t = tuple(sorted(w-v for w in row))
        counts[0,v%n,t] += 1
        counts[1,v//n,t] += 1
    return poses,counts


def choices(n, labels, B, path):
    # Derive endpoint constraints directly from the complete color graph.
    m = len(labels)
    out,rev = [[] for _ in labels],[[] for _ in labels]
    degree = [0]*m
    count = 0
    for i,x in enumerate(labels):
        for j in (i+1,i+n):
            if j >= m or (j == i+1 and j%n == 0):
                continue
            if labels[j] in (x,7-x):
                continue
            selected = (i,j) in B
            if selected:
                count += 1
                degree[i] += 1
                degree[j] += 1
            even = (i//n+i%n)%2 == 0
            a,b = (i,j) if selected == even else (j,i)
            out[a].append(b)
            rev[b].append(a)
    assert count == len(B)
    ends = {i for i in range(m) if len(out[i])+len(rev[i])<2}
    assert ends == ({0,1} if path else set())
    assert all(degree[i]==2-int(i in ends) for i in range(m))

    # Iterative Kosaraju search for strongly connected components.
    marked,order = set(),[]
    for i in range(m):
        if i in marked:
            continue
        stack = [i]
        while stack:
            u = stack.pop()
            if u < 0:
                order.append(~u)
            elif u not in marked:
                marked.add(u)
                stack.append(~u)
                stack.extend(out[u])
    marked.clear()
    for i in order[::-1]:
        if i in marked:
            continue
        comp = [i]
        marked.add(i)
        for u in comp:
            for v in rev[u]:
                if v not in marked:
                    comp.append(v)
                    marked.add(v)
        if len(comp)==1:
            continue
        arcs = [(u,v) for u in comp for v in out[u] if v in comp]
        assert len(arcs) < 18
        idx = {v:i for i,v in enumerate(comp)}
        options = []
        for bits in range(1<<len(arcs)):
            excess = [0]*len(comp)
            for r,(u,v) in enumerate(arcs):
                if bits>>r & 1:
                    excess[idx[u]] += 1
                    excess[idx[v]] -= 1
            if not any(excess):
                options.append({edge(u,v) for r,(u,v) in enumerate(arcs) if bits>>r & 1})
        assert len(options)>1 and not options[0]
        yield options


def unite(parent, x, y):
    def find(u):
        while u in parent:
            u = parent[u]
        return u
    a,b = find(x),find(y)
    if a==b:
        return False
    parent[a] = b
    return True


def prune(m, B, groups):
    while True:
        loose = set().union(*(s for g in groups for s in g))
        fixed = B-loose
        parent = {}
        for a,b in fixed:
            assert unite(parent,a,b)
        roots = list(range(m))
        for i in parent:
            a = i
            while a in parent:
                a = parent[a]
            roots[i] = a
        def closes(edges):
            local = {}
            return any(not unite(local, roots[i],roots[j]) for i,j in edges)
        kept = []
        for group in groups:
            local = set().union(*group)
            # A closed circuit necessarily misses a vertex if another
            # nontrivial component still needs edges. The components
            # are vertex-disjoint, each with positive residual degree.
            assert local & B
            options = [s for s in group if len(groups)==1 or not closes((B&local)^s)]
            assert options and not options[0]
            if len(options)>1:
                kept.append(options)
        if groups == kept:
            return fixed, loose, kept
        groups = kept


def count(n, labels, B, path):
    groups = list(choices(n,labels,B,path))
    print('Factors before connectivity checks',sorted(Counter(map(len,groups)).items()))
    fixed, loose, groups = prune(len(labels),B,groups)
    print('Remaining factors',sorted(Counter(map(len,groups)).items()))
    if path:
        fixed.add((0,1))  # One formal edge joins the two forced endpoints.
    pending = {v for e in loose for v in e}
    adj = defaultdict(set)
    for i,j in fixed:
        adj[i].add(j)
        adj[j].add(i)
    assert all(len(adj[v])==2-int(v in pending) for v in range(len(labels)))
    used,pairs = set(),{}
    for v in pending:
        if v in used:
            continue
        u,prev = v,None
        while True:
            assert u not in used
            used.add(u)
            nxt = adj[u]-{prev}
            if not nxt:
                break
            prev = u
            u, = nxt
        assert u in pending and u != v
        pairs[u],pairs[v] = v,u
    assert len(used)==len(labels)

    # A state is a matching on endpoints of all unfinished paths, weighted
    # by the number of distinct ways of obtaining it. Any premature cycle
    # formed by an added edge permanently violates connectedness.
    def code(M):
        return tuple(sorted((a,b) for a,b in M.items() if a<b))
    def key(g):
        return min((i%n,i//n) for s in g for e in s for i in e)
    states = {code(pairs):1}
    for g in sorted(groups,key=key):
        local = set().union(*g)
        options = [(B&local)^s for s in g]
        vertices = {i for e in local for i in e}
        for s in options:
            assert Counter(i for e in s for i in e) == Counter(vertices)
        new = Counter()
        for state,value in states.items():
            M = dict(state)
            M.update((b,a) for a,b in state)
            for s in options:
                t = M.copy()
                for a,b in s:
                    x,y = t.pop(a),t.pop(b)
                    if x == b:
                        if t:
                            break
                    else:
                        t[x],t[y] = y,x
                else:
                    new[code(t)] += value
        states = new
    assert set(states)=={()}
    return states[()]


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    n = 400
    for path in (False,True):
        print('400 x 400', 'path' if path else 'cycle')
        L,B = make(n,path,0)
        P,Q = make(n,path,1)
        assert L==P and len(B^Q)==3200
        assert trace(n,L,B,path)==trace(n,P,Q,path)
        del P,Q
        ans = count(n,L,B,path)
        print('Connected covers under unrestricted rotations',ans)
        assert ans == 2**80
