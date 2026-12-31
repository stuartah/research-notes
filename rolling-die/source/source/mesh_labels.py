"""Row-at-a-time labels for the linear-area construction. No switch input.

Use n, bands = plan(vertices, arcs) for a valid oriented grid graph.
Then row(n, bands, y, path) gives row y as a string. The generator rows(...)
streams the board. Even on small inputs, materializing the square can take
a lot of space. The per-row interface avoids having to do so.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from mesh import plan, final_bands, chain
from verify import bg, move, roll, S, E, F, C
from squares import tile, square

def row(n,bands,y,path=False,ending=None):
    assert 0<=y<n and n>=176+20*len(bands) and n%8==0
    if y>=n-4:return C[y-n+4]*(n//4)
    base=''.join(str(bg(y,x)[0])for x in range(4))*(n//4)
    if y<12:
        if path and y<len(F):return F[y]+base[len(F[y]):]
        return base
    i,z=divmod(y-12,20)
    if z>=17 or i>=len(bands)+8:return base
    if i<len(bands):ops=bands[i]
    else:
        if ending is None:ending=final_bands(n)
        ops=ending[i-len(bands)]
    line=list(base)
    for a,g in ops:
        if isinstance(g,tuple) or g=='S':
            k,j=divmod(z,5)
            p=move(bg(0,a),S,k)
            if j:p=roll(p,S)
            digits=[move(move(p,E,r),S,max(0,j-1))[0]for r in range(5)]
        else:digits=tile(a%4,g)[0][z]
        line[a:a+len(digits)]=map(str,digits)
    return ''.join(line)

def rows(n,bands,path=False):
    ending=final_bands(n)
    for y in range(n):yield row(n,bands,y,path,ending)

def test():
    n=400
    b=[[(j,g)for j in range(a,n,10)]for _ in range(2)
       for g,a in zip('ABSCD',(1,3,2,0,2))]
    for path in (False,True):
        ref,_=square(n,2,iter([0]*80),path)
        for i,s in enumerate(rows(n,b,path)):
            assert list(map(int,s))==ref[i]
        assert i+1==n
    print('Both 400 x 400 label arrays agree in every cell.')
    from hashlib import sha256
    n,bands=plan(*chain(1))
    tests={0,1,8,9,11,12,13,n-5,n-4,n-1}
    for i,ops in enumerate(bands):
        if any(isinstance(g,tuple)for _,g in ops):
            tests.update(12+i*20+j for j in range(17))
    tests.update(12+20*(len(bands)+j) for j in range(8))
    ending=final_bands(n)
    for path in (False,True):
        h=sha256()
        for y in sorted(tests):
            r=row(n,bands,y,path,ending)
            assert len(r)==n and set(r)<=set('123456')
            h.update(r.encode('ascii'))
        print('Path' if path else 'Cycle',n,'side',len(tests),'sampled rows',h.hexdigest())
if __name__=='__main__':test()

