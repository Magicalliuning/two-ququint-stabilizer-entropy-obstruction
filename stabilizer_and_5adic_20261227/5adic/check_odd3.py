if not __debug__: raise RuntimeError('run without -O')
"""Finite algebra for ODD3. All parameters retained in truncated polynomial rings."""
import argparse
from fractions import Fraction
from math import factorial
from itertools import product
from check_adic5 import ring,poly

def exp(X):
    return sum((pow(factorial(i),-1,5)*X**i for i in range(5)),poly(0))

def slopes(tamper):
    viable=[];tot=0
    for a,b in product(range(5),repeat=2):
        d=a+b
        if d<2:continue
        for k in range(d-1,(3*(d-1)+1)//2):
            assert 2*k<3*(d-1)
            R=Fraction(k,d-1)
            eps=(-1)**(k+d-1)
            tot+=1
            if eps==1:
                if a<4: continue
                if k>=6:
                    assert (a*(a-1)-2*a)%5!=0
                    continue
            elif k>=3:
                assert (a-1)%5 or b and a<4
                continue
            else: assert False
            viable.append((a,b,k,R))
    assert [(a,b,k) for a,b,k,r in viable]==[(4,0,3),(4,1,4),(4,2,5)]
    assert all(r==1 for a,b,k,r in viable)
    print('PASS',tot,'position/pole triples with R>=1; only',viable)
    if tamper:
        assert Fraction(7,6)>1
        assert (-1)**(7+7-1)==-1
        print('REJECT using the unshifted term alone for the competing odd sign at (4,3,7)')
def top(tamper):
    x,y,s,t,u,a,b,c=ring(5,3)
    p=a+b*y+c*y**2
    cut=exp(s*x)*exp(t*y)
    H=(x+3*u+(x+3*u)**4*p)*(x-3*u+(x-3*u)**4*p)
    Q=(cut*H).coeff(4,4)
    Qn=(exp(-s*x)*exp(-t*y)*H).coeff(4,4)
    k=(Q*Qn).coeff(0,0,2,4,4)
    assert not k and not (Q*Qn)
    print('REJECT using the t_2=0 slice for the quadratic coefficient: terms cancel')
    assert (Q*Q).coeff(0,0,2,4,4)==3*c**2
    H=(x+3*u+a*(x+3*u)**4*y**4)*(x-3*u+a*(x-3*u)**4*y**4)
    Q=(cut*H).coeff(4,4)
    Qn=(exp(-s*x)*exp(-t*y)*H).coeff(4,4)
    assert (Q*Qn).coeff(0,0,2,0,4)==-a**2
    print('PASS isolated X^4 Y^4 [s^2 u^4] = -a^2')
    if tamper:
        assert (Q*Q).coeff(0,0,2,0,4)!=-a**2
        print('REJECT same sign in reverse factor')
def wron(tamper):
    x,y,a,b,c,*z=ring(2,28)
    p=a+b*y+c*y**2
    F=[sum((z[5*i+j]*y**j for j in range(5)),poly(0)) for i in range(5)]
    A=x+x**4*p;R=sum((w*x**i for i,w in enumerate(F)),poly(0))
    U=A*R.diff(0)-R*A.diff(0);V=A*R.diff(1)-R*A.diff(1)
    assert U==(-F[0]+x**2*F[2]+x**3*(2*F[3]+p*F[0])+x**4*(3*F[4]+2*p*F[1]))
    assert V==x*F[0].diff(1)+x**2*F[1].diff(1)+x**3*F[2].diff(1)+x**4*(F[3].diff(1)+p*F[0].diff(1)-p.diff(1)*F[0])
    assert 2*V.coeff(4)-U.coeff(3).diff(1)==p*F[0].diff(1)-3*p.diff(1)*F[0]
    assert not ((z[0]+z[1]*(a+b*y)**3)**2).coeff(0,4)
    L=y+b
    U=z[0]*L+z[1]*(L**4+a*L**2+2*a**2)
    assert not (U**2).coeff(0,4)
    assert all(not ((L**2+a)*U.diff(1)-3*2*L*U).coeff(0,j) for j in range(1,5))
    print('PASS Wronskians in 28 formal parameters, including the shifted quadratic case')
    if tamper:
        assert ((z[0]+z[1]*p**2)**2).coeff(0,4)
        print('REJECT spurious p^2 in the kernel')
def high(tamper):
    x,y,a,b,c,h=ring(2,4)
    F=a*x**2+b*x*y+c*y**2
    for j in range(4):
        H=h*x**4*y**j
        W=2*c*h*x**3*y**(j+2)+b*h*x**4*y**(j+1)
        # -1/2=2 and -2/3=1 in F5
        G=[x*W.diff(i)-W*x.diff(i)+H*F.diff(i)-F*H.diff(i) for i in range(2)]
        assert not G[0]
        assert G[1]==(2-3*j)*3*c*h*x**4*y**(j+1)
        assert G[1]
    print('PASS four lifting obstructions X^4 Y^j for j=0..3')
    if tamper:
        assert not (x**4*y**5)
        print('REJECT extrapolation to j=4; isolated-top test required')
def degree(tamper):
    x,y=ring(2)
    for a,b in product(range(5),repeat=2):
        if a+b<2: continue
        H=x**a*y**b
        assert x*H.diff(0)-H or x*H.diff(1)
    assert x*(x**4*y).diff(0).diff(0)-2*(x**4*y).diff(0)
    # H_j at t^n with the first two positions of degree <=1 and <=4.
    deg=[None,1,4]+[8]*12
    for j,top,lim in [(1,1,4),(2,2,2),(3,3,0),(4,4,-1)]:
        upper=-1
        for a,b in product(range(1,12),repeat=2):
            for c in range(3): # derivation corrections at cost 4c
                n=a+b+2*j+4*c
                if n>8+top or (n-j)%2:continue
                f=min(8,deg[a]+deg[b]-j+4*c)
                if f<0:continue
                upper=max(upper,min(8,8+top-n) if n-f<=top else -1)
        assert upper<=lim,(j,upper,lim)
    print('PASS all degree slots through t^12, upper bounds 4,2,0,empty')
    if tamper:
        assert not (x*x.diff(0)-x or x*x.diff(1))
        print('REJECT injectivity in degree one')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--tamper',action='store_true');args=ap.parse_args()
    for fn in (slopes,top,wron,high,degree):fn(args.tamper)
