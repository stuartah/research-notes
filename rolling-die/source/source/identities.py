"""Check the identities with disjoint sets, using labels for external ends.
Independent of the strip compiler. Lowercase x,y,z mean h,v,hv reflections.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from itertools import product
# All pairs use local column indices. Uppers are in the first block.
trans={
 'J':(6,[(0,1),(4,5),(2,10),(3,11),(6,9),(7,8)]),
 'x':(6,[(0,1),(4,5),(2,6),(3,7),(8,11),(9,10)]),
 'y':(6,[(0,3),(1,2),(4,8),(5,9),(6,7),(10,11)]),
 'z':(6,[(2,5),(3,4),(0,8),(1,9),(6,7),(10,11)]),
 'L':(5,[(0,9),(1,2),(3,4),(5,6),(7,8)]),
 'R':(5,[(4,5),(0,1),(2,3),(6,7),(8,9)])}
def check(w,state,word):
    for op,i in word:
        k,pairs=trans[op];assert 0<=i<=w-k
        parent={}
        def find(a):
            while a in parent:a=parent[a]
            return a
        def add(a,b):
            u,v=find(a),find(b)
            assert u!=v,(i,op,'closed component')
            parent[u]=v
        for a,b in state:add(a,b)
        for a in range(w):
            if not i<=a<i+k:add(a,a+w)
        def lane(x):return i+x if x<k else i+x-k+w
        for a,b in pairs:add(lane(a),lane(b))
        runs={}
        for a in list(range(w,2*w))+[v for edge in state for v in edge if v<0]:
            runs.setdefault(find(a),[]).append(a-w if a>=w else a)
        state={tuple(sorted(d)) for d in runs.values()}
        assert all(len(p)==2 for p in state)
    return state
def cups(start,n):return {(i,i+1)for i in range(start,start+2*n,2)}
def reading(s):return ' '.join(str(i)+str(j)for i,j in sorted(s))
def run():
    slide=[('J',0),('J',0),('z',0)]
    assert check(6,cups(2,2)|{(-2,0),(-1,1)},[('y',0)])==cups(0,3)|{(-2,-1)}
    for k in (3,4):
        seq=slide+([('z',2)] if k==4 else [])
        w=2*k+1
        start={(-1,0)}|cups(1,k);finish={(-1,2*k)}|cups(0,k)
        assert check(w,start,seq)==finish
        assert check(w,finish,[({'J':'x','z':'y'}[g],w-6-i)for g,i in seq])==start
    print('Three- and four-cup slides in both directions, two-strand join verified')
    for w in range(16,257,8):
        start={(-2,0),(-1,1)}|cups(2,w//2-1)
        seq=[(g,j+1)for r in (0,8) for g,_ in slide for j in range(r,w,16)]
        seq.extend(('y',i)for r in (0,8) for i in range(r+7,w-1,16))
        assert check(w,start,seq)=={(-2,0),(-1,w-1)}|cups(1,w//2-1)
    print('Final pairs checked at every multiple of eight from 16 through 256')
    for q in ('L','R'):
        p=cups(0,5)
        for g,j in zip('Jx'+q+'yz',[1,3,2,0,2]):
            p=check(10,p,[(g,j)])
            print(g,j,reading(p))
        assert p==cups(0,5)
    print('Both five-operation words restore the consecutive pairs')
    # The introductory example with extra routes when rotations are allowed.
    b='156454651'
    for word in ('EESSWWNE','EESWWSEE'):
        top,e,s=1,2,3
        visited=[0];digits='1'
        for d in word:
            v=visited[-1]+dict(E=1,W=-1,N=-3,S=3)[d]
            assert v//3==visited[-1]//3 or d in 'NS'
            x,y=int(b[visited[-1]]),int(b[v]);assert y not in (x,7-x)
            top,e,s={'E':(7-e,top,s),'W':(e,7-top,s),'N':(s,e,7-top),'S':(7-s,e,top)}[d]
            digits+=str(top);visited.append(v)
        assert sorted(visited)==list(range(9))
        want=''.join(b[i]for i in visited)
        if word=='EESSWWNE':assert digits==want
        else:assert digits[5]=='3' and want[5]=='4'
        print(word,'board',want,'ordinary',digits)

def check_old_join():
    # Uljaj, Spanning a fully labeled rectangle with a rolling die, §8.
    # The two short horizontal pairs are fixed. Enumerate the remaining
    # path by testing opposite-pair adjacency only.
    a=list(map(int,"156 644 551 115 244 422 113 331 622 136 551 633 156".replace(" ","")))
    assert len(a)==39
    def paths(i,unused,word):
        if i==38:
            if not unused:yield word
            return
        for d,l in zip('NESW',[-3,1,3,-1]):
            j=i+l
            if j not in unused or abs(l)==1 and j//3!=i//3:continue
            if a[j] in (a[i],7-a[i]):continue
            yield from paths(j,unused-{j},word+d)
    words=sorted(paths(2,set(range(3,36))|{38},''))
    assert len(words)==3
    valid=0
    for w in words:
        t,e,s=6,5,3
        i=2;ok=True
        for d in w:
            t,e,s={'E':(7-e,t,s),'W':(e,7-t,s),'N':(s,e,7-t),'S':(7-s,e,t)}[d]
            i+=dict(N=-3,E=1,S=3,W=-1)[d]
            if a[i]!=t:ok=False
        valid+=int(ok)
        print('Uljaj rigid patch',w,'ordinary with port pose',ok)
    assert valid==1
if __name__=='__main__':
    run()
    check_old_join()
