"""Check the operation bounds and the worked layout (assertions on)."""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from itertools import product
from mesh import cell, compile_list, seam, fold, plan, K
from pathlib import Path
from build_board import read
from mesh_labels import row
from check_mesh import trace
def check():
    # All local possibilities. An empty site and each of the six
    # passive wire orientations are included once.
    shapes={''.join(k) for k in product('io.',repeat=4)
            if 'i' in k and 'o' in k and k.count('.')in (1,2)}
    shapes|={''.join(k)for k in product('.*',repeat=4) if k.count('*')in (0,2)}
    peak=high=count=0
    for sh in sorted(shapes):
        for cut in ([False,True] if 'i' in sh else [False]):
            t,seq,b=cell(sh,cut)
            count+=1
            costs=[];n=t;left=0;right=0
            assert sum(k[0]=='b' for k in seq)<=10
            assert sum(k[0]=='d' for k in seq)<=12
            for kind,i,*tag in seq:
                if kind=='b':left+=n-i;costs.append(7*(n-i));n+=2
                elif kind=='d':right+=n-i-2;costs.append(1+7*(n-i-2));n-=2
                else:costs.append(1)
            d,ops,k=compile_list(t,seq)
            assert left<=93 and right<=180
            assert sum(costs)==len(ops)<=1924 and k<=28 and n==d==b
            assert all(0<=x and x+(5 if g=='S' else 6)<=34 for x,g in ops)
            peak=max(peak,k);high=max(high,len(ops))
    print('Local programs',count,'maximum active ends',peak,'maximum operations',high)
    ss=[]
    for a,b in product((0,4,8),repeat=2):
        g=(40-a)//2
        cost=g*b+7*(4*b+6)+(g-2)*(b+4)
        ops=seam(a,b)
        assert cost==len(ops)<=642
        assert all(0<=x and x+6<=52 for x,g in ops)
        if b<=4:assert cost<=378
        ss.append(cost)
    print('Horizontal operations (row-major)',ss)
    assert 378+642+1924==2944 and 20*2944==58880
    V,E=read(Path(__file__).with_name('square.json'))
    m,nm,(r,c)=fold(V,E)
    assert (r,c)==(2,6) and set(m)==set(product((0,1),(2,3)))
    cut=min(V)
    table=[]
    for y in range(2):
        line=[len(seam(y*4,y*4))]
        for j in (2,3):
            v=(y,j);t,seq,b=cell(m[v],nm[v]==cut)
            if v==(0,2):
                assert seq==[('b',i)for i in (4,5,6,7)]+[('d',i)for i in (1,0,0,0)]
            if v==max(m):assert seq.pop()==('d',0)
            line.append(len(compile_list(t,seq)[1]))
        table.append(line)
    print('Worked layout',table)
    assert table==[[114,235,214],[354,74,73]]
    n,bands=plan(V,E)
    assert sum(h+max(u,v) for h,u,v in table)==len(bands)==777 and n==15720
    # Before padding, the two free ends in column 3 must be joined.
    M,circles=trace(K*c,[o for g in bands for o in g],{},{},False)
    assert circles==0 and M=={x:x^1 for x in range(K*c)}
    for path in (True,False):
        for y in (0,1,8,9,11,12,15,28,n-5,n-4,n-1):
            a=row(n,bands,y,path)
            assert len(a)==n and set(a)<=set('123456')
    print('Initial bands',len(bands),'total',len(bands)+8,'side',n,'padding',n-176-20*len(bands))
if __name__=='__main__':check()

