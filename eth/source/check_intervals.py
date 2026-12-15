"""Walsh interval checks. All algebra except reported real bounds is exact."""
from itertools import product
from math import comb, prod
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
import json
getcontext().prec=60

def mass(n,R,b):
    return sum(comb(n,j) for j in range(b,n+1,R))
def best(n,R):
    return min(range(R),key=lambda b:(mass(n,R,b),-b))
def cap(Q,R):
    d=R-((Q-1+R)%2)
    assert R>=2
    return (2*(2/(D('3.141592653589793')*(Q-1))).sqrt()*(-D(d*d-1)/(2*Q)).exp()/
            (1-(-D(4*d*d)/Q).exp()))
def cut_dp(n,R):
    dp=[0]
    for j in range(n+1):
        dp.append(comb(n,j)+min(dp[-R:]))
    return min(dp[-R:])
def rates(r,Q,R):
    s=D(64)
    c=1+8/s**2
    beta=cap(Q,R)
    y=(c+s**-16)*beta
    def H(x):return -(x*x.ln()+(1-x)*(1-x).ln())/D(2).ln()
    lg=2*Q*D(r).ln()/D(2).ln()+96
    assert lg<=201326592 and 6*R<=Q and c*R/Q<=D('.5')
    cost=H(c*(R-1)/Q)+1/D(r)+8/s**5+(c+y)*H(y/(c+y))
    return dict(r=r,Q=Q,R=R,log2_threshold=str(lg),beta=str(beta),cost=str(cost))
def check_mass():
    tests=0
    for Q in range(2,101):
        for R in range(1,Q+1):
            limit=cap(Q,R) if R>=2 else None
            for n in range(Q):
                if R>n+1:continue
                b=(n+R)//2 % R
                assert mass(n,R,best(n,R))*R<=2**n
                optimum=mass(n,R,best(n,R))
                assert optimum==mass(n,R,b)
                if n==Q-1:
                    assert optimum==cut_dp(n,R)
                    if limit is not None:assert D(mass(n,R,b))/2**n<=limit
                if limit is not None:assert D(optimum)/2**n<=limit
                tests+=1
    return tests

def chi(s,x):return (-1)**((s&x).bit_count())
def scalar(m,R,s,T):
    b=best(m-1,R)
    j=s.bit_count()
    L=max(0,j-(j-1-b)%R)
    U=j+(b-j)%R if R<=m else m
    assert L<=j<=U and U-L<R
    z=F(0)+sum(1-F(T,i+1) for i in range(m) if s>>i&1)
    return (-1)**j*sum((-1)**k*prod((z-l)/(k-l) for l in range(L,U+1) if l!=k) for k in range(L,U+1))
def matrix(m,R,t):
    N=1<<m
    p=[scalar(m,R,s,t) for s in range(N)]
    return [sum(chi(s,u)*p[s] for s in range(N))*F(1,N) for u in range(N)]
def blocks():
    count=0
    for m in range(1,8):
        for R in range(1,m+2):
            assert matrix(m,R,0)==[1]+[0]*((1<<m)-1)
            for i in range(m):
                M=matrix(m,R,i+1)
                face=[v for v in range(1<<m) if not (v>>i&1)]
                cut=[s for s in face if s.bit_count()%R==best(m-1,R)]
                vals={s:sum(chi(s,v)*M[v] for v in face) for s in cut}
                for v in face:
                    assert M[v]==sum((vals[s]*chi(s,v) for s in cut), F(0))/len(face),(m,R,i,v,M[v],vals,cut)
                    count+=1
    return count

# Two copies, two occupied opposite slots per copy. Clauses
# (x0 or x1) and (not x2 or x3) have target words 1111 and 0000.
# Same-face character rows collapse to signed singletons after substitution.
mod=5**3
def val(x):return x.numerator*pow(x.denominator,-1,mod)%mod
def mul(a,b,J):
    return [sum(a[i]*b[j-i] for i in range(j+1))%mod for j in range(J)]
def add(a,b):return [(i+j)%mod for i,j in zip(a,b)]
def scale(a,b):return [v*b%mod for v in a]
def jets(f,t,J):
    y=[val(f(t+i)) for i in range(J)]
    out=[y[0]]+[0]*(J-1)
    if J>1:out[1]=(y[1]-y[0])%mod
    if J>2:
        out[2]=(y[2]-2*y[1]+y[0])*pow(2,-1,mod)%mod
        out[1]=(out[1]-out[2])%mod
    return out
def choose(n,j):return comb(n,j) if n>=0 else (-1)**j*comb(j-n-1,j)
def pipeline(R):
    J=R
    zero=[0]*J
    one=[1]+[0]*(J-1)
    bits=list(product(range(2),repeat=4))
    answer=0
    for t in range(1,5):
        A=jets(lambda z:matrix(4,R,z)[0],t,J)
        B=jets(lambda z:matrix(4,R,z)[15],t,J)
        direct=zero
        interp=zero
        def evaluate(x,u,b):
            lanes=[]
            for i in range(4):
                w=add(scale(A,u[i]),scale(B,u[i^2]))
                w[0]=(-A[0]*b[i]+B[0]*x[i^2])%mod
                lanes.append(w)
            a,c,e,f=lanes
            return mul(add(add(a,c),scale(mul(a,c,J),-1)),add(one,add(scale(e,-1),mul(e,f,J))),J)
        for x in bits:
            mu=tuple(-v for v in x)
            direct=add(direct,evaluate(x,x,mu))
            for u in bits:
                if sum(u)>=J or any(i>j for i,j in zip(u,x)):continue
                for b in product(*(range(5-sum(u)) if v else [0] for v in x)):
                    left=4-sum(u)-sum(b)
                    if left<0:continue
                    w=prod(choose(a,j) for a,j in zip(mu,b))
                    w*=sum((-1)**j*comb(sum(x)-sum(u),j)*choose(4-sum(u)-j-sum(mu),left-j)
                           for j in range(min(J-1-sum(u),left,sum(x)-sum(u))+1))
                    interp=add(interp,scale(evaluate(x,u,b),w))
        assert direct==interp
        G=one
        for a in range(1,5):
            if a!=t:
                for _ in range(J):G=mul(G,[t-a,1]+[0]*(J-2),J)
        quot=[]
        for j in range(J):
            quot.append((interp[j]-sum(G[i]*quot[j-i] for i in range(1,j+1)))*pow(G[0],-1,mod)%mod)
        answer+=prod((-a)**J for a in range(1,5) if a!=t)*sum(v*(-t)**i for i,v in enumerate(quot))
    assert answer%mod==sum(bool(a or b) and bool(1-c or d) for a,b,c,d in bits)==9
    return answer%mod
rows=[rates(1131,9924030,3877),rates(2013,9171940,3729)]
assert [round(D(x['cost']),8) for x in rows]==[D('0.00909377'),D('0.00899903')]
print(json.dumps(dict(rates=rows,face_entries=blocks(),counts=[pipeline(R) for R in (2,3)],mass_cases=check_mass()),indent=2))
