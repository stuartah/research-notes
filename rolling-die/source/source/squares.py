"""Build the squares of the final proposition and physically trace the rolls.
Test every reflection and horizontal phase of the six-lane block, and
enumerate all matching sequences of the four cores, including middle rungs.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from verify import A,J,F,C,E,S,N,W,move,roll,step,bg,color,patch,product,Counter
from random import Random
from functools import lru_cache
V=5
@lru_cache(None)
def tile(a,g):
    h=g in 'BD';v=g in 'CD'
    ref=bg(0,a+5*h)
    src=(1,5 if h else 2,4 if v else 3)
    repl={k:u for x,y in zip(src,ref) for k,u in [(x,y),(7-x,7-y)]}
    def flip(mask):
        return sum(1<<(j^2 if (v if j%2==0 else h) else j)
                   for j in range(4)if mask>>j&1)
    ix=list(range(5,-1,-1) if h else range(6))
    iy=list(range(16,-1,-1) if v else range(17))
    m=patch('J')
    return ([[repl[int(J[i][j])] for j in ix]for i in iy],
            [[flip(m[i][j])for j in ix]for i in iy])
def local():
    for a,g in product(range(4),'ABCD'):
        b,m=tile(a,g)
        visited=set()
        for y in [0,16]:
            for x in range(6):
                if (y,x) in visited:continue
                u=(y,x);p=bg(y,a+x);arrival=N if y==0 else S
                while 0<=u[0]<17:
                    i,j=u;assert 0<=j<6 and u not in visited and b[i][j]==p[0]
                    visited.add(u);assert m[i][j]>>arrival&1
                    d,=[k for k in range(4) if m[i][j]>>k&1 and k!=arrival]
                    arrival=d^2;p=roll(p,d);u=step(u,d)
                assert p==bg(u[0],a+u[1])
        assert len(visited)==102
    print('All 16 reflected and translated six-lane templates verified.')
    for a in range(4):
        states=[]
        for k in range(4):
            p=move(bg(0,a),S,k)
            u=[move(p,E,j) for j in range(5)]
            v=[move(roll(p,S),E,j)for j in range(5)]
            for j in (0,4):assert v[j]==roll(u[j],S)
            for j in (0,4):
                assert u[j]==bg(5*k,a+j) and v[j]==bg(5*k+1,a+j)
            out=[]
            for m in range(32):
                if any(m>>j&1 and color(u[j][0])==color(v[j][0]) for j in range(5)):continue
                seen=m;edges=set()
                for j in range(4):
                    if not (seen>>j)&3:
                        seen|=3<<j;edges.add(j)
                if seen==31:out.append((m,edges))
            assert [m for m,_ in out]==[1,4,16]
            states.append(out)
        good=[tuple(t[0] for t in w)for w in product(*states)
              if all(not (r[1]&s[1]) for r,s in zip(w,w[1:]))]
        assert good==[(1,16,1,16),(16,1,16,1)]
    print('All 81 combinations of rung choices checked in each of four phases.')
def square(n,k,choices,path):
    assert n%40==0 and n>=176+100*k
    b=[[bg(y%4,x%4)[0] for x in range(n)]for y in range(n)]
    m=[[V]*n for _ in range(n)]
    m[0]=[6,12]*(n//2)
    if path:
        for y,(r,z) in enumerate(zip(F,patch('F'))):
            b[y][:6]=map(int,r);m[y][:6]=z
    y=12
    def layer(g,starts):
        nonlocal y
        for a in starts:
            if g=='S':
                bit=next(choices)
                for j in range(4):
                    p=move(bg(0,a),S,j);z=y+5*j
                    for i in range(5):
                        b[z][a+i]=move(p,E,i)[0]
                        q=move(roll(p,S),E,i)
                        for l in range(1 if j==3 else 4):b[z+1+l][a+i]=move(q,S,l)[0]
                    r=(bit+j)%2
                    for x in (a+1-r,a+3-r):
                        m[z][x:x+2]=[3,9];m[z+1][x:x+2]=[6,12]
            else:
                t,u=tile(a%4,g)
                for l in range(17):b[y+l][a:a+6]=t[l];m[y+l][a:a+6]=u[l]
        y+=20
    for _ in range(k):
        for g,i in zip('ABSCD',(1,3,2,0,2)):layer(g,range(i,n,10))
    for r in (0,8):
        for g in 'AAD':layer(g,range(r+1,n,16))
    for r in (0,8):layer('C',range(r+7,n-1,16))
    assert y+4==176+100*k
    for i,(r,z)in enumerate(zip(C,patch('C'))):
        b[n-4+i]=list(map(int,r))*(n//4)
        m[n-4+i]=z*(n//4)
    return b,m
def follow(b,m,path):
    n=len(b);seen={};p=A;pt=(0,0);last=None
    while pt not in seen:
        y,x=pt;assert 0<=y<n and 0<=x<n and b[y][x]==p[0]
        seen[pt]=p
        D=[j for j in range(4)if m[y][x]>>j&1]
        if last is None:
            assert D==([S] if path else [E,S]);d=D[0]
        else:
            D.remove(last^2)
            if not D:
                assert path and pt==(0,1);break
            d,=D
        p=roll(p,d);pt=step(pt,d);last=d
    assert len(seen)==n*n
    if path:assert pt==(0,1)
    else:assert pt==(0,0)and last==N and p==A
    return seen,list(map(Counter,m)),list(map(Counter,zip(*m)))
if __name__=='__main__':
    local()
    n,k=400,2
    L=n*k//10
    rng=Random(68)
    for path in (False,True):
        for bits in ([0]*L,[1]*L,[rng.randrange(2)for i in range(L)]):
            it=iter(bits)
            b,m=square(n,k,it,path)
            assert next(it,None) is None
            sig=follow(b,m,path)
            if not any(bits):prior,base,mask=sig,b,m
            assert sig==prior and base==b
            assert sum((u^v).bit_count() for x,y in zip(m,mask)
                       for u,v in zip(x,y))==80*sum(bits)
        print(n,'by',n,'path'if path else 'cycle',L,'switches, three settings, all poses, shapes and distances checked.')
