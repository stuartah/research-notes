"""Finite exact tests of forest placement and weighted conditional expectations.

Small graphs test the combinatorics below the asymptotic size threshold.
Run in standard Python 3.10 or later with assertions enabled.
"""
from collections import Counter
from itertools import product
from random import Random
import json


def forest(N, clauses, H, tally):
    edges = [(x, N+j) for j, clause in enumerate(clauses) for x in clause]
    deg = Counter(x for x, _ in edges)
    heavy = {x for x in deg if deg[x]>H}
    adjacency = [[] for _ in range(N+len(clauses))]
    for x,y in edges:
        if x not in heavy:
            adjacency[x].append(y)
            adjacency[y].append(x)
    assert max(map(len,adjacency))<=H
    owners = {}
    seen = set()
    parts = []
    for root in range(len(adjacency)):
        if root in seen:
            continue
        queue = [root]
        seen.add(root)
        parent = {}
        for x in queue:
            for y in adjacency[x]:
                if y not in seen:
                    seen.add(y)
                    queue.append(y)
                    parent[y] = x
        rem = {x:[x] for x in queue}
        first = len(parts)
        for x in reversed(queue):
            if x==root or len(rem[x])>=H:
                for y in rem[x]:
                    owners[y] = len(parts)
                parts.append(rem[x])
            else:
                rem[parent[x]].extend(rem[x])
        v,b = len(queue),len(parts)-first
        assert b*H<=2*v if v>=H else b==1
        e = sum(len(adjacency[x]) for x in queue if x<N)
        cross = sum(owners[x]!=owners[y] for x in queue if x<N
                    for y in adjacency[x])
        assert cross<=e-v+b and (v>=H or not cross)
    assert len(owners)==N+len(clauses) and max(map(len,parts))<=H**2
    wt = [sum(x<N for x in p) for p in parts]
    X = [(x,y) for x,y in edges if x not in heavy and owners[x]!=owners[y]]
    E = [(owners[x],owners[y]) for x,y in X]
    assert max(Counter(p for pair in E for p in pair).values(),default=0)<=H**3
    B = max(1,(len(edges)+3*N-1)//(3*N))
    bounded = max(deg.values(),default=0)<=3
    C = 1 if bounded else 2*B
    assert len(E)*H<=(C*H+2*(1+3*B))*N
    assert len(heavy)*H<=(0 if bounded else 3*B*N)
    tally.update(graphs=1,incidences=len(edges),crossings=len(E),
                 repeated_variables=sum(d>1 for d in deg.values()),
                 heavy_graphs=int(bool(heavy)),bounded_graphs=int(bounded),
                 parallel_part_pairs=int(len(set(E))<len(E)))
    return wt,E,heavy,X,owners,B


def scaled_agreement(edge,other,fixed,L):
    # L^2 times the probability the ordered word pairs coincide.
    # At most two independent equality constraints. Count connected
    # components with and without pinned labels to evaluate the probability.
    blocks = []
    for x,y in zip(edge,other):
        group = {x,y}
        for old in blocks.copy():
            if group & old:
                group.update(old)
                blocks.remove(old)
        blocks.append(group)
    loss = 0
    for group in blocks:
        labels = {fixed[x] for x in group if x<len(fixed)}
        if len(labels)>1:
            return 0
        loss += sum(x>=len(fixed) for x in group) - int(not labels)
    assert 0<=loss<=2
    return L**(2-loss)


def place(wt,E,r,Q,H,B,tally):
    words = list(product(range(r),repeat=Q))
    N,L = sum(wt),len(words)
    D = L*L
    pairs = Counter(E)
    def predicted(fixed):
        # All expectations scaled by r to keep arithmetic integral.
        val = Q*(r-1)*sum(w*w for w in wt)
        for i,a in enumerate(fixed):
            for j,b in enumerate(fixed[:i]):
                val += 2*wt[i]*wt[j]*(r*sum(x==y for x,y in zip(a,b))-Q)
        for edge,count in pairs.items():
            for other,n in pairs.items():
                val += r*count*n*(scaled_agreement(edge,other,fixed,L)-1)
        return val

    def direct(choices):
        counts = Counter((choices[i],choices[j]) for i,j in E)
        value = r*(D*sum(c*c for c in counts.values())-len(E)**2)
        for t in range(Q):
            sizes = [0]*r
            for x,w in zip(choices,wt):
                sizes[x[t]] += w
            value += r*sum(s*s for s in sizes)-N*N
        return value

    def check(fixed):
        val = predicted(fixed)
        completions = L**(len(wt)-len(fixed))
        if completions<=1024:
            exact = sum(direct(fixed+s) for s in product(words,repeat=len(wt)-len(fixed)))
            assert val*completions==exact
            tally.update(exhaustive_prefixes=1,enumerated_completions=completions)
        return val

    fixed = ()
    val = check(fixed)
    limit = r*(Q*H**2*N + 2*D*H**3*len(E))
    assert val<=limit<=7*r*B*D*H**3*N
    for _ in wt:
        children = [(check(fixed+(w,)),w) for w in words]
        assert sum(u for u,w in children)==L*val
        val,w = min(children)
        fixed += (w,)
        tally.update(greedy_steps=1)
    assert val==direct(fixed) and val<=limit
    for t in range(Q):
        for g in range(r):
            size = sum(wt[j] for j,a in enumerate(fixed) if a[t]==g)
            assert (r*size-N)**2 <= r*val
    return fixed,val


def test(N,clauses,H,r,Q,rng,tally):
    wt,E,heavy,X,owner,B = forest(N,clauses,H,tally)
    fixed,Zr = place(wt,E,r,Q,H,B,tally)
    D = r**(2*Q)
    h = (len(E)+D-1)//D
    used = Counter()
    slots = {}
    extra = set()
    for xy,(a,d) in zip(X,E):
        cell = fixed[a],fixed[d]
        if used[cell]<h:
            slots[xy] = cell,used[cell]
            used[cell] += 1
        else:
            extra.add(xy[0])
    overflow = len(E)-len(slots)
    assert len(extra)<=overflow and r*overflow**2<=Zr
    assert len(set(slots.values()))==len(slots) and not (extra & heavy)
    tally.update(overflows=overflow,overflow_graphs=int(bool(overflow)))
    signs = [[rng.randrange(2) for _ in c] for c in clauses]
    # At T=0 the slots hold the original bits. For each assignment compare
    # the routed clause values to direct evaluation including isolated bits.
    for x in product(range(2),repeat=N):
        measured = {i:x[i] for i in heavy|extra}
        array = {v:x[i] for (i,j),v in slots.items()}
        def get(i,j):
            if i in measured:
                return measured[i]
            if (i,j) in slots:
                return array[slots[i,j]]
            assert fixed[owner[i]]==fixed[owner[j]]
            return x[i]
        direct = [any(x[i]^s for i,s in zip(c,sgn)) for c,sgn in zip(clauses,signs)]
        routed = [any(get(i,N+j)^s for i,s in zip(c,sgn))
                  for j,(c,sgn) in enumerate(zip(clauses,signs))]
        assert direct==routed
        tally.update(assignment_comparisons=1)


def run():
    seed = 16725
    rng = Random(seed)
    tally = Counter()
    cases = [(3,[]),(4,[[0],[1,2]]),(5,[[0,1,2],[2,3,4],[0,2,4]]),
             (8,[[0,i,(i%7)+1] for i in range(1,8)]),
             (9,[[i,(i+1)%9,(i+3)%9] for i in range(9)])]
    for N in (5,7,9):
        for m in (N//2,N,2*N):
            clauses = set()
            while len(clauses)<m:
                clauses.add(tuple(sorted(rng.sample(range(N),rng.randint(1,3)))))
            cases.append((N,sorted(clauses)))
    for N,clauses in cases:
        for H in (4,9):
            for r,Q in ((2,1),(2,2),(3,1)):
                test(N,clauses,H,r,Q,rng,tally)
    return dict(seed=seed,scope="Finite checks below the asymptotic threshold.",
                H=[4,9],alphabets_and_lengths=[[2,1],[2,2],[3,1]],checks=tally)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    print(json.dumps(run(),indent=2))
