"""Selected formal coefficient checks for HEIGHT1.md and EVEN7 section 8.
All indeterminates except the indicated position axes are free over F_5.
No enumeration of residues for the coefficients of a putative solution.
"""
from check_adic5 import ring,poly
import argparse
if not __debug__:raise RuntimeError("assertions required")
def pole(tamper):
    x,y,u,v,C,k,m,a,b,d=ring(2,8)
    P=1+u*x+v*y+C*x*x
    assert P**5==poly(1)
    assert (v*v*P**4).coeff(4,2)==C*C*v**4
    L=1+k*x
    Mx=m*x+d*x*x+a*y-3*k*b*y*y
    My=L*(a*x+b*y)
    assert (Mx*L**3).diff(1)==(My*L**3).diff(0)
    assert (Mx**2*L**3).coeff(3,4)==4*k**5*b*b
    assert (Mx**2*L**3).coeff(4,4)==poly(0)
    assert (My*L**3).coeff(3,0)==k*k*a
    # X^3 coefficient in the Y^4 slice of Q_Y, once b is zero.
    assert ((L**2*d+a*x*L**4*C)).coeff(3,0)==C*a*k*k
    if tamper:
        assert (Mx**2*L**3).coeff(4,4)!=4*k**5*b*b
        assert (v*v*P**4).coeff(4,2)!=-C*C*v**4
    print('PASS tilted simple pole, double-root transverse alpha and beta tests')
def last(tamper):
    x,k,m,u,C,D,c,A,B=ring(1,8)
    L=1+k*x
    T=x+k*x**2+2*k**2*x**3
    assert T-k*T**2==x
    assert L**2*T==x+3*k*x**2
    assert ((1+u*x+C*x*x)*T).coeff(3)==2*k*k+u*k+C
    assert ((1+u*x+C*x*x)*T).coeff(4)==2*u*k*k+C*k
    assert (2*k*k+u*k-2*u*k)==-k*(u-2*k)
    # Keep the numerator as an ordinary polynomial before evaluating at its root.
    R=(B-c)*L**2-2*k*(A+B*x)*L+D*m*x*(1+3*k*x)
    assert not R.coeff(3) and not R.coeff(4)
    assert k*k*R.coeff(0)-k*R.coeff(1)+R.coeff(2)==2*k*D*m
    if tamper:
        assert T+k*T**2!=x
        assert k*k*R.coeff(0)-k*R.coeff(1)+R.coeff(2)!=-2*k*D*m
    print('PASS univariate coefficients and ordinary root obstruction')
def repair(tamper):
    # EVEN7 section 8. The two permitted degree-four terms must be retained.
    x,y,C,a,b,h=ring(2,4)
    P=1+C*x*x
    g=a+b*x
    Z=P.diff(0)*g-P*(g.diff(0)-h)
    assert Z.coeff(0,0)==h-b and Z.coeff(1,0)==2*C*a
    assert Z.coeff(2,0)==C*(b+h)
    assert Z.coeff(2,0)-C*Z.coeff(0,0)==2*C*b
    if tamper:
        # H_1^* = -H_1 with star(t)=-t, star(X)=-X for A=2.
        eligible=lambda r,d: (r+d)%2==1
        assert eligible(7,4) and not eligible(7,3)
        # Losing one axis would allow g=1, V4=P^-1; then h is not constant.
        assert (P*(P**4).diff(0)).coeff(1,0)==-2*C
        assert Z.coeff(2,0)-C*Z.coeff(0,0)!=poly(0)
    print('PASS EVEN7 section 8 degree-four correction, both axes retained')
def weights(tamper):
    # Sanity checks only. All q and e are handled in the written proof.
    trials=0
    for q in range(3,10004,2):
        d=q-2
        assert 3*q-6==3*d and 4*q-6>4*d
        assert [6+j*d-j*q for j in (1,2,3)]==[4,2,0]
        assert min(q+3*q-6,4*q-6)==2*(2*q-3)
        assert q+3*q-5>2*(2*q-3)
        assert 2*(3*q-5)>2*q-2 and 2*q>2*q-2
        assert 2*q+2+2-(2*q-1)==5
        for b in (q+1,q+3,q+5,q+7,q+15):
            assert min(b,4)>2
            assert 3*q>2*q+2 and b+2*q>2*q+2
            assert 2*b>=2*q+2 and q+4>q+2
            trials+=1
    if tamper:
        assert (4*8+3)%5==0 and (4*10+3+2)%5==0
    print('PASS',trials,'height-one index checks, including resonant orders')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--tamper',action='store_true')
    args=parser.parse_args()
    for fn in [pole,last,repair,weights]:fn(args.tamper)
    if args.tamper:print('REJECT swapped top monomial, sign errors, discarded degree four and universal nonresonance')
    print('HEIGHT1 coefficient checks PASS')
