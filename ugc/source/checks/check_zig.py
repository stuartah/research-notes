"""Small exact checks of disjoint shifts, the recurrence and the operator square."""
from itertools import product
from fractions import Fraction as F
import json

def mul(x,y):
    z=0
    for _ in range(8):
        if y & 1:
            z ^= x
        x <<= 1
        if x & 256:
            x ^= 0x11b
        y >>= 1
    return z

def run():
    P=range(256)
    assert all(len(set(mul(a,b) for b in P))==256 for a in P[1:])
    A=[x+2*y+252*x*y for x,y in product(range(2),repeat=2)]
    good=[b for b in P[1:] if len({a^mul(b,c) for a in A for c in A})==16]
    assert len(good)>=255-4**2*3**2
    b=good[0]
    pairs=list(product(A,repeat=2))
    # Even for this tiny seed, deliberately outside the mixing regime, each
    # pair of shifts and the graph index can be recovered from the endpoints.
    shifts=[a^mul(b,c) for a,c in pairs]
    def rotation(x,i):
        return x^shifts[i//16]^shifts[i%16]
    def graph(x,i,a,c,t):
        return ((rotation(x,i^a)+t)%256,i^a^mul(b,c))
    samples=0
    for x,i in product(range(0,256,17),P):
        seen=set()
        for t in range(8):
            for a,c in pairs:
                y,j=graph(x,i,a,c,t)
                assert (y,j) not in seen
                seen.add((y,j))
                assert rotation((y-t)%256,j^mul(b,c))==x
                samples+=1
    # The unshifted and rotated seed are conjugate. Check all Walsh coefficients.
    def spectrum(S):
        return sorted(sum((-1)**((z&x).bit_count()) for x in S) for z in P[1:])
    assert spectrum(A)==spectrum([mul(b,c) for c in A])
    def f(x):
        return (x**3+31*x+10)%59
    for x in P:
        lhs=F(sum(f(rotation(x,i)) for i in P),256)
        rhs=F(sum(f(x^s^t) for s,t in product(shifts,repeat=2)),256)
        assert lhs==rhs
    return dict(seed_field=2,port_field=256,rotations=len(good),
                disjoint_and_inverse_checks=samples,squared_operator_checks=256,
                nonconstant_character_checks=255,scope='Small seed outside mixing regime')
if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(json.dumps(run(),indent=2))
