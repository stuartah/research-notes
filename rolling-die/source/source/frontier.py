"""A second local check via row subsets. No degree propagation or elimination.
Counts fillings on each patch and checks their connectivity by component
merging. Uses the printed digits and independently computed background colors.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from collections import Counter
from itertools import product
from verify import J,F,C,patch
def scan(kind,left,right):
    rows={'J':J,'F':F,'C':C}[kind];h=len(rows)
    v=[[(3 if y%2 else x%2+1)for x in range(-left,len(r)+right)]
       for y,r in enumerate(rows)]
    for y,r in enumerate(rows):
        for j,d in enumerate(r):v[y][j+left]=min(int(d),7-int(d))
    w=len(v[0]);full=(1<<w)-1
    # The downward bits completely determine the vertical interface.
    # Formal incoming edges at the two endpoints consume one degree.
    front={3 if kind=='F' else full:[()]}
    for y in range(h):
        nxt={};allow=sum(1<<i for i in range(w-1)if v[y][i]!=v[y][i+1])
        below=full if y==h-1 else sum(1<<i for i in range(w)if v[y][i]!=v[y+1][i])
        for up,strings in front.items():
            for side in range(1<<(w-1)):
                if side&~allow:continue
                down=0
                for i in range(w):
                    used=(up>>i&1)+(side>>i&1)+(side*2>>i&1)
                    if not 1<=used<=2:break
                    if used==1:down|=1<<i
                else:
                    if down&~below:continue
                    nxt.setdefault(down,[]).extend(s+((side,down),)for s in strings)
        front=nxt
    target=0 if kind=='C' else full
    stats=Counter()
    for layout in front[target]:
        boss=list(range(w*h));cycles=0
        def rep(a):
            while a!=boss[a]:a=boss[a]
            return a
        for y,(side,down) in enumerate(layout):
            for i in range(w):
                for bit,stride in ((side,1),(down if y<h-1 else 0,w)):
                    if bit>>i&1:
                        a=rep(y*w+i);b=rep(y*w+i+stride)
                        if a==b:cycles+=1
                        else:boss[b]=a
        stats[cycles]+=1
        if cycles==0:
            # Compare with the first method, including every side edge.
            ref=patch(kind)
            for y,(side,down)in enumerate(layout):
                for i in range(w):
                    expected=ref[y][i-left] if left<=i<w-right else 5
                    if kind=='F' and y==0 and i>=6:expected=[6,12][i-6]
                    assert side>>i&1==expected>>1&1
                    assert down>>i&1==expected>>2&1
    assert stats[0]==1
    print(kind,'guards',left,right,'counts by number of interior cycles',sorted(stats.items()))
if __name__=='__main__':
    for a,b in product(range(2),repeat=2):scan('J',a,b)
    scan('F',0,2)
    scan('C',0,0)
