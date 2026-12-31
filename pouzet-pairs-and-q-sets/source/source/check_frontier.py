"""Finite parameter checks. The structural exclusions are proved in the text."""
import sympy as S

def joint():
    """Use all three integer bounds (10)-(12), including the smallest degrees."""
    boundary=0
    exceptional=[]
    pairs=0
    cases=0
    for q in range(3,251):
        bound=(24*q-9)//5
        t=bound+1
        assert 4*q<=bound
        for c in range(1,q//2+1):
            b=q-c
            cap=lambda x:max(4*x,24*x//5-1)
            assert b>=2 and cap(b)==24*b//5-1
            assert cap(c)+cap(b)<=bound
            pairs+=1
        for j in range(1,q):
            r=q+j
            for d in range(j,q):
                cases+=1
                s=q-d
                # Each possible k is in the interval [lo,hi].
                lo=max(d,t-s-max(4*s,s+q+1))
                hi=min(2*r,s-1+4*r-t)
                if 4*r-1<t or lo>hi:
                    continue
                if 4*s<=s+q+1:
                    assert 2*t<=4*r+3*s+q<=9*q-s
                    assert 3*q+5*s<=16
                    exceptional.append((q,t,s,d,r,lo,hi))
                    continue
                assert 5*j>q-1 and 5*(3*d-2*j)<q+4 and d==j
                assert s>d and s>=2 and r==s+2*d
                assert t==5*s+4*d-1
                assert (lo,hi)==(4*d-1,4*d)
                assert 4*s-1>max(4*(s-1),s+q,q+2)
                assert t-q-1>=9
                for z in range(2,2*d+1,2):
                    assert 5*s+4*d-z<t and 4*q+d-z+1<t
                boundary+=1
    assert exceptional==[(3,13,1,2,5,7,7)]
    print("Theorem 23 through q = 250:",pairs,"component budgets and",cases,"triples (q,j,d).")
    print("Endpoint (q,t,s,d,r,k_min,k_max):",exceptional[0])
    print("Other boundary triples requiring the structural argument:",boundary)
    print("General upper bounds in degrees 3 through 15:",[(24*q-9)//5 for q in range(3,16)])

def cost():
    checks=0
    for c in range(1,141):
        for a in range(1,c+1):
            for j in range(1,a+1):
                upper=4*c+max(0,min(4*j-1,a-j-2))
                assert upper<=4*c+max(0,(4*a-9)//5)
                if upper>4*c:assert 4*(c+j)-upper<=24*c-5*upper-8
                checks+=1
    print("Connected graph refinement through cost 140:",checks,"tuples.")

def residual():
    t=21
    cases={}
    for d in range(1,5):
        s=5-d
        for r in range(6,6+d):
            for k in range(d,2*r+1):
                if min(4*r-1,s-1+4*r-k,s+k+max(4*s,s+6))>=t:
                    cases.setdefault((d,r),[]).append(k)
    assert cases=={(1,6):list(range(1,7)),(2,7):list(range(6,10)),(3,8):[11,12],(4,9):[13,14,15]}
    print("Quintic target 21 before structural exclusions:",cases)
    for z in (2,4,6):
        for k in (11,12):
            m=16-2*z-(k-z)
            assert m<=3
            assert 16-2-k>=2

def cross():
    R,J,K,t=S.symbols('R J K t')
    g=t*t*R+t*J+K
    H=S.expand(g**3)
    assert H.coeff(t,2)==3*R*K**2+3*J**2*K
    assert H.coeff(t,3)==6*R*J*K+J**3
    assert H.coeff(t,4)==3*R**2*K+3*R*J**2
    B=S.expand(g**4)
    assert B.coeff(t,2)==4*R*K**3+6*J**2*K**2
    assert B.coeff(t,3)==12*R*J*K**2+4*J**3*K
    print("All five crossing coefficients in the 24- and 19-point reductions checked.")

if __name__=="__main__":
    joint()
    cost()
    residual()
    cross()

def retention():
    for k in range(6,10):
        b=(k-1)//2-1
        assert 3+k-b+12 == [20,20,21,21][k-6]
        assert 18-k>8
        assert (21-(3+k-1)>=12)==(k<=7)
        if k==8: assert 21-(3+k-2)==12
        if k==9:
            assert 21-2-k==2*(14-k)==10
            assert 3+k+10==22
    print("Quintic quadratic-coefficient retention budgets verified for k = 6, 7, 8, 9.")

if __name__=="__main__":
    retention()
