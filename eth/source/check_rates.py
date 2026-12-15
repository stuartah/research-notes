"""Evaluate fixed-array estimates with high precision scalar arithmetic."""
from decimal import Decimal as D, getcontext
from math import comb
import json

def cost(r,Q,R,cluster,sharp):
    s=D(64)
    assert r>=2 and Q>=6*R and Q<=64**4
    h=R-1
    n=Q-((Q-h)%2)
    if sharp:
        b=D(n+h+2)/(h+1)/(1+3*D((n+1)//2)).sqrt()*(-D(h*h-h%2)/(2*n+2)).exp()
    else:
        b=2*(-D(h*h)/(2*Q-2)).exp()
    C,y,extra=(D(3),13*b,D(0))
    if cluster:
        C=1+8/s**2
        y=(C+s**-16)*b
        extra=8/s**5
    x=C*h/Q
    assert x<=D('0.5')
    def H(x): return -(x*x.ln()+(1-x)*(1-x).ln())/D(2).ln()
    a=[H(x),1/D(r)+extra,(C+y)*H(y/(C+y))]
    lg=(2*Q*(r.bit_length()-1) if r & (r-1)==0 else 2*Q*D(r).ln()/D(2).ln())
    assert lg<=201326592
    return dict(r=r,Q=Q,R=R,forest=cluster,ratio_bound=sharp,lg_D=str(lg),
                subsets=str(a[0]),groups_and_bits=str(a[1]),measurements=str(a[2]),total=str(sum(a)))
def finite_tail():
    count=0
    for Q in range(2,90):
        for h in range(1,Q):
            n=Q-((Q-h)%2)
            mass=comb(n,(n-h)//2)
            rhs=(-D(h*h-h%2)/(2*n+2)).exp()/(1+3*D((n+1)//2)).sqrt()
            assert D(mass)/2**n<=rhs
            tail=sum(comb(n,j) for j in range((n-h)//2+1))
            assert tail*2*(h+1)<=mass*(n+h+2)
            for m in range(Q):
                x=sum(comb(m,j) for j in range((m-h)//2+1))
                assert x*2**n<=tail*2**m
                count+=1
    return count
if __name__=='__main__':
    getcontext().prec=55
    result=[cost(*x) for x in [(4096,8388608,14426,False,False),
             (4096,8388608,13353,True,False), (1024,10066329,14690,True,False), (4096,8388608,12902,False,True), (4096,8388604,11754,True,True), (1024,10066324,12942,True,True), (1131,9924030,12846,True,True)]]
    print(json.dumps(dict(s=64,estimates=result,tail_tests=finite_tail()),indent=2))
