"""Exact bounds for the rank-two symmetry and near-rank theorem."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
if not __debug__:raise RuntimeError("assertions required")
def up(x):
    k=10**14
    n=isqrt((x.numerator*k*k)//x.denominator)
    assert F(n,k)**2<=x<F(n+1,k)**2
    return F(n+1,k)
def mat(a,b,c,d):return a,b,c,d
I=(1,0,0,1)
def mul(u,v):
    a,b,c,d=u;e,f,g,h=v
    return ((a*e+b*g)%5,(a*f+b*h)%5,(c*e+d*g)%5,(c*f+d*h)%5)
def inv(u):
    a,b,c,d=u;return d,-b%5,-c%5,a
def orders():
    G=[q for q in product(range(5),repeat=4) if (q[0]*q[3]-q[1]*q[2])%5==1]
    def power(q,n):
        x=I
        for j in range(n):x=mul(x,q)
        return x
    assert len(G)==120
    A=(-1%5,0,0,-1%5);B=(0,4,1,4)
    assert set(q for q in G if power(q,2)==I)=={I,A}
    C={q for q in G if power(q,3)==I}-{I}
    assert C==set(mul(mul(inv(h),B),h)for h in G) and len(C)==20
    T={q for q in G if power(q,5)==I}-{I}
    assert T==set(mul(mul(inv(h),(1,0,j,1)),h)for h in G for j in range(1,5))
    assert len(T)==24
    print('PASS SL2(5) involution and all order-three/order-five models',len(C),len(T))
def bound():
    p=F(49,625);g=F(78449,10**6)
    assert p<g<F(25,316)
    assert min(F(1,12),F(29,320),F(78545,10**6),F(157,2000),F(23,288),F(7899,100000),F(78499,10**6))>g
    assert F(1,13)+(F(9,16)-F(4,26))**2/100>g
    assert F(5,64)+4*F(1,16)**2/25>g
    assert F(55764253,711000000)>p
    assert F(1,13)+F(13,144)*(F(52,100)-F(5,13))**2>p
    D=up(p-F(1,13))
    a=F(34,100)
    assert D<F(39,1000) and a*a>F(1,13)+up(F(12,13))*D
    def general(t):return F(1,13)+(D+2*a*up(2*t)+2*t)**2
    def stationary(t):return p+(2*D*(2+2*up(F(2))*a)+(2*up(F(2))*a+2*up(t))**2)*t
    for fn,t in ((general,F(1,2500000)),(stationary,F(1,25000))):
        assert t<F(1,50) and (1-2*t)**2>F(52,100)
        assert fn(t)<g
        print('PASS tail <=',t,'would force truncated P <',up(fn(t)**2),'<',g)
        if '--tamper' in sys.argv:assert fn(2*t)>g
    if '--tamper' in sys.argv:
        assert F(5,64)+2*F(1,16)**2/25<g
        print('REJECT doubled tails and only two forced local zeros')
if __name__=='__main__':orders();bound();print('RANK GAP PASS')

