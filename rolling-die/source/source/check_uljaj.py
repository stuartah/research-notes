"""Count covers of Uljaj's printed pieces under two rules, then whole boards.
Independent of mesh.py and verify.py. Coordinates are zero-based.
Source: https://github.com/luljaj/rolling-die-np at
e66bec0db4b21567cfb6b5411a1b718ccc0cec54, paper/paper.tex, Sections 7-8.
The paths at the two top-left endpoints of the frame have one real edge.
A virtual stub there names the terminal and never imposes a pose.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from collections import Counter
from itertools import combinations
from functools import lru_cache

R='156 644 551 115 244 422 113 331 622 136 551 633 156'.split()
F='111515 424444 642262 311333 133115 462244 626662 333533 156215 444444'.split()
A=(1,2,3)
def roll(p,d):
    t,e,s=p
    return ((s,e,7-t),(7-e,t,s),(7-s,e,t),(e,7-t,s))[d]
def move(p,d,k):
    for i in range(k%4):p=roll(p,d)
    return p
def bg(y,x):return move(move(A,1,x),2,y)
poses={move(move(move(A,1,i),2,j),1,k) for i in range(4) for j in range(4) for k in range(4)}
assert len(poses)==24
@lru_cache(None)
def ok(t,neigh,ord_rolls):
    if ord_rolls:return any(p[0]==t and all(roll(p,d)[0]==z for d,z in neigh)
                            for p in poses)
    return all(z not in (t,7-t)for d,z in neigh)
def enumerate_covers(rows,kind,ordinary):
    """A state is a matching on exposed ends and named terminals.
    Frontier slot x is vertical, slot w carries the horizontal edge.
    Each new degree-two cell splices two ends, converting unused edges
    into new ends. Reject a splice that closes a component.
    """
    h,w=len(rows),len(rows[0])
    X={(i,j):int(v) for i,s in enumerate(rows) for j,v in enumerate(s)}
    # Real top ports for the guarded join. Virtual ones for the two
    # endpoints in either the frame alone or the complete board.
    top=range(w if kind=='join' else 2)
    if kind=='join':
        for j in top:X[-1,j]=bg(-1,j-1)[0]
    if kind!='board':
        for j in range(w):X[h,j]=bg(h,j-int(kind=='join'))[0]
    DP=Counter({tuple((j,w+1+j)for j in top):1})
    for y in range(h):
        for x in range(w):
            z=X[y,x];new=Counter()
            neighbors=(X.get((y-1,x)),X.get((y,x+1)),X.get((y+1,x)),X.get((y,x-1)))
            opt={}
            for a,b in combinations(range(4),2):
                if y==h-1 and kind!="board" and 2 not in (a,b):continue
                if any(neighbors[d] is None and not (y==0 and x in top and d==0)for d in (a,b)):continue
                clue=tuple((d,neighbors[d]) for d in (a,b) if neighbors[d] is not None)
                if ok(z,clue,ordinary):opt.setdefault((a==0,b==3),[]).append((a,b))
            for pairs,k in DP.items():
                m=dict(pairs);m.update((b,a)for a,b in pairs)
                for a,b in opt.get((x in m,w in m),()):
                    incoming=[i for i in (x,w) if i in m]
                    if len(incoming)==2 and m[x]==w:continue
                    loose=[m[i] for i in incoming]
                    if 1 in (a,b):loose.append(w)
                    if 2 in (a,b):loose.append(x)
                    assert len(loose)==2
                    rem=[p for p in pairs if not any(i in p for i in incoming)]
                    rem.append(tuple(sorted(loose)))
                    new[tuple(sorted(rem))]+=k
            DP=new
    return DP
def guards():
    return [str(bg(y,-1)[0])+r+str(bg(y,3)[0])for y,r in enumerate(R)]
def board(starts):
    # Width 6. Two rigid steps and no switches. Each joining
    # operation is described by the column of the first upper pair.
    n=13+16*len(starts)
    a=[[str(bg(y,x)[0]) for x in range(6)]for y in range(n)]
    for y,z in enumerate(F):a[y]=list(z)
    for i,x in enumerate(starts):
        flip=x==4
        o=5 if flip else x
        src=(1,5 if flip else 2,3)
        rename={j:r for k,l in zip(src,bg(0,o))for j,r in ((k,l),(7-k,7-l))}
        for y,s in enumerate(R):
            for j,v in enumerate(s):a[12+16*i+y][o-j if flip else o+j]=str(rename[int(v)])
    return [''.join(r)for r in a]
def stats(rows,kind):
    ordinary,free=[enumerate_covers(rows,kind,k)for k in [True,False]]
    return sum(ordinary.values()),sum(free.values()),len(free)
def by_degrees(rows,kind):
    """Independent check of the two free-spin tiles by degree propagation.
    Count covers by pairing, using a traversal only after every edge is fixed.
    """
    h,w=len(rows),len(rows[0])
    V={(y,x):int(t) for y,r in enumerate(rows)for x,t in enumerate(r)}
    portals={(h-1,x):x for x in range(w)}
    portals.update({(0,x):w+1+x for x in range(w if kind=='join' else 2)})
    E={(v,z)for v in V for i,j in ((0,1),(1,0))
       if (z:=(v[0]+i,v[1]+j)) in V and V[z] not in (V[v],7-V[v])}
    adj={v:{e for e in E if v in e}for v in V}
    out=Counter()
    def solve(D,free,chosen):
        while free:
            for v in sorted(V):
                a=adj[v]&free
                if not 0<=D[v]<=len(a):return
                if a and D[v] in (0,len(a)):
                    free-=a
                    if D[v]:
                        chosen|=a
                        for u,z in a:D[u]-=1;D[z]-=1
                    break
            else:
                e=min(free);free.remove(e)
                solve(D.copy(),free.copy(),chosen.copy())
                chosen.add(e)
                for u in e:D[u]-=1
        if any(D.values()):return
        g={v:[]for v in V}
        for u,v in chosen:g[u].append(v);g[v].append(u)
        seen=set();pairs=[]
        for v in sorted(portals):
            if v in seen:continue
            q=[v];seen.add(v)
            for a in q:
                for z in g[a]:
                    if z not in seen:seen.add(z);q.append(z)
            assert q[-1]in portals and q[-1]!=v
            pairs.append(tuple(sorted((portals[v],portals[q[-1]]))))
        if len(seen)==len(V):out[tuple(sorted(pairs))]+=1
    solve({u:2-int(u in portals)for u in V},E,set())
    return out
def main():
    for rows,kind,total,groups in [(guards(),'join',167,17),(F,'frame',52,7)]:
        O,U=(enumerate_covers(rows,kind,k)for k in (True,False))
        assert by_degrees(rows,kind)==U
        assert sum(O.values())==1 and sum(U.values())==total and len(U)==groups
        assert U[next(iter(O))]==7
        print(kind,'ordinary 1, free',total,'port pairings',groups,'original pairing 7')
    for starts,answer in [([1,3],1484),([3,1],1414)]:
        rows=board(starts)
        assert len(rows)==45 and all(len(r)==6 for r in rows)
        assert stats(rows,'board')==(1,answer,1)
        print('Width 6, height 45. Join offsets',starts,'ordinary 1, free',answer)
if __name__=='__main__':main()

