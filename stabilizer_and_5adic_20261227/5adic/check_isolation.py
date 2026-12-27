"""ISOLATION.md, exact constants. Square-root enclosures are upwards on 10^-15 grid."""
from fractions import Fraction as F
from math import isqrt
import csv,sys
if not __debug__:raise RuntimeError('assertions required')
def up(x):
    a=10**15
    k=isqrt(x.numerator*a*a//x.denominator)
    assert F(k,a)**2<=x<F(k+1,a)**2
    return F(k+1,a)
def low(x):return up(x)-F(1,10**15)
P0=F(1,13);target=F(49,625);ep=F(1,10**9)
def five(tamper):
    u=F(1,4000);h=F(9,16000);delta=F(1,400)
    assert 25*ep<=F(2,5)*u**2 and 5*u*u<=h*h
    assert F(1,5)+u<=F(201,1000)
    assert 5*(5*up(ep)+F(601,1000)*h)<delta
    assert 1-2*delta**2>3*F(1,2)**2
    assert 4*delta==F(1,10)**2 and F(1,10)+6*delta<=F(115,1000)
    assert 8*delta<=F(115,1000) and 3*delta/(F(1,2)-8*delta)<F(115,1000)
    peak=low(1-2*F(115,1000)**2-2*delta**2)
    assert 2*(1-peak)<F(165,1000)**2
    assert F(8,5)*F(165,1000)*F(3,4)<F(1,5)
    assert F(1,5)+F(5,4)*u<F(201,1000)
    assert (1-F(201,1000)**2/2)**2>F(9,10)
    assert (F(1,5)+u*u)/5+up(5*ep)<F(201,1000)**2
    assert 2*up(F(201,1000))*F(201,1000)<F(181,1000)
    assert F(201,1000)+F(181,1000)<low(F(1,5))
    assert F(1,13)+(F(9,16)-F(4,26))**2/100>target+ep
    assert F(1,25)*(1+F(24**2,524))>target+ep
    assert (1-1500000*ep/2)**2>F(9,10)
    if tamper:
        assert 5*(5*up(10*ep)+F(601,1000)*h)>delta
        assert 2*(1-peak)>F(16,100)**2
    print('PASS order-five phase stability, two other sharp spaces and margin 10^-9')
def compare(y,t,z):
    # y = P(w)-1/13, t >= tangent^2, z upper bound on P(z)-1/13.
    r=up(t)
    H=up(F(12,13))
    D=low(y)
    op=up(P0+H*up(y))
    A=2*H+2*op+2*up(F(2))*r+H*t
    err=t*A+(1+t)**2*up(z)
    assert t*H<low(P0)
    return D-err
def robust(tamper):
    for L,t in [(F(76950999,10**9),F(2,1000)),(F(77119,10**6),F(5,1000)),(target,F(13,1000))]:
        gap=compare(L-P0,t,F(0))
        assert gap>0
        if tamper:assert compare(L-P0,t+F(1,1000),F(0))<0
        print('PASS flat exclusion',L,t,gap)
    for e,t in [(ep,F(1,10**9)),(F(1,15000000),F(1,5000000))]:
        gap=compare(target+e-P0,t,target-P0)
        assert gap>0
        assert (up(t)+up(2*200*e))**2<F(1,10)
        if tamper:assert compare(target+e-P0,10*t,target-P0)<0
        print('PASS subthreshold exclusion',e,t,gap)
def orders(tamper):
    def decode(n):return tuple(n//(5**j)%5 for j in range(4))
    def act(g,x):
        return tuple(sum(v*y for v,y in zip(z,x))%5 for z in zip(*g))
    count=0;bound=0;orders=set()
    with open('classes.tsv') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if int(row['sign'])!=1:continue
            A=tuple(decode(int(row['col%d'%i])) for i in range(4))
            count+=int(row['orbit'])
            for i in range(4):
                x=decode(5**i);y=(0,)*4
                for m in range(1,31):
                    x=act(A,x)
                    y=tuple((v+w)%5 for v,w in zip(y,x))
                    if m==int(row['matrix_order']):
                        assert x==decode(5**i)
                        break
                else:raise ValueError('order')
                n=m if not any(y) else 5*m
                orders.add(n);bound=max(bound,n)
    assert count==9360000 and bound==30
    # sin(pi/30)>sin(3.1/30)>0.1 by the integral remainder.
    x=F(31,300)
    assert x-x**3/6>F(1,10)
    for d,l in [(F(2,1000),F(1)),(F(13,1000),F(1,100))]:
        assert 4*d*l/(1+d)**2>F(1,2000)
    assert 1-(F(499,501))**2>F(1,8000)
    if tamper:assert 4*F(13,1000)*F(1,100)/(1+F(13,1000))**2<F(1,1900)
    print('PASS affine unitary orders',sorted(orders),'global ray infidelity > 1/8000')
if __name__=='__main__':
    t='--tamper' in sys.argv
    five(t);robust(t);orders(t)
    if t:print('REJECT excess phase error, enlarged radii and overstated uniform separation')
    print('ISOLATION PASS')
