if not __debug__: raise RuntimeError('run without -O')
"""Finite coefficient verification in characteristic five for EVEN3.md."""
from check_adic5 import ring,poly
from itertools import product
import argparse

def qone(tamper):
    x,y,k,u,v,a,b,c=ring(2,6)
    P=1+u*x+v*y+k**2*x**2
    m=x*(1+u*x+v*y+k*x)
    n=m*P**4
    assert n.diff(1)==v*x*(k**2*x**2-k*x)*P**3
    assert n.coeff(4,0)==k*(u-2*k)**2
    assert (m**2*P**4).coeff(4,0)==poly(0)
    # Compare Y^4 in M_X and Y^3 in M_Y using closedness.
    L=1+k*x;U=a+b*x
    z=(c-b)*L**2+U*2*k*L
    def eval_minus_inv(poly0):
        # returns k^2 times the value of x=-1/k, polynomial degree <=2.
        assert all(i<=2 and j==0 for i,j,*_ in poly0)
        return sum(((-1)**i*k**(2-i)*poly0.coeff(i,0) for i in range(3)),poly(0))
    assert not eval_minus_inv(z)
    assert eval_minus_inv(x*(1+3*k*x))==2*k
    print('PASS q=1 closedness, cyclic fourth coefficient and transverse contradiction')
    if tamper:
        assert not eval_minus_inv(x*(1+k*x))
        assert n.coeff(4,0)!=k*(u+2*k)**2
        print('REJECT deleting the shift by kX and reversing the discriminant sign')
def qtwo(tamper):
    x,y,a,b,c,d=ring(2,4)
    P=(1+a*x)*(1+b*x)+c*y;J=P.diff(1)
    assert (J*J*P**4).coeff(2,3)==4*a*b*c**5
    assert (J*J*P**4).coeff(4,2)==a**2*b**2*c**4
    P=(1+a*x)*(1+b*x)
    log=P.diff(0)*P**4
    assert (log**2).coeff(4,0)==2*a*b*(a-b)**4
    # The Y-fourth contribution of P0(d_x f)^2 is zero if
    # f_4=0, f_3 constant, f_2 affine.
    F=y*(x+x**2+x**3+x**4)+y**2*(c+d*x)+a*y**3
    assert not (P*(F.diff(0))**2).coeff(4,4)
    L=1+a*x;R=d*L**4*y**4
    assert ((L*R.diff(0).diff(0)-2*L.diff(0)*R.diff(0))*4).coeff(3,4)==d*a**5
    print('PASS q>=2 mixed 2,3 and 4,2, discriminant 4,4 and square-branch 3,4 checks')
    if tamper:
        assert ((L*R.diff(0).diff(0)+2*L.diff(0)*R.diff(0))*4).coeff(3,4)!=d*a**5
        assert (2*a*b*(a-b)**4)!=2*a*b*(a+b)**4
        print('REJECT opposite derivative and discriminant signs')
def shear(tamper):
    # The constant term of E(a dX^2)E(b dX dY)E(c dY^2) on even monomials.
    from flint import nmod_mat
    from math import factorial
    even=[(i,j) for i,j in product(range(5),repeat=2) if (i+j)%2==0]
    def f(i,j,a,b,c):
        ans=0
        for m in range(min(i,j)+1):
            if (i-m)%2:continue
            l=(i-m)//2;n=(j-m)//2
            ans+=a**l*b**m*c**n*factorial(i)*factorial(j)*pow(factorial(l)*factorial(m)*factorial(n),-1,5)
        return ans%5
    A=nmod_mat([[f(i,j,*t) for i,j in even] for t in product(range(5),repeat=3)],5)
    assert A.rank()==13
    print('PASS actual F5 quadratic phases detect all 13 even coefficients, rank',A.rank())
    if tamper:
        A=nmod_mat([[f(i,j,a,0,c) for i,j in even] for a,c in product(range(5),repeat=2)],5)
        assert A.rank()==9
        print('REJECT diagonal phases alone, rank',A.rank())
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--tamper',action='store_true');args=ap.parse_args()
    for fn in (shear,qone,qtwo):fn(args.tamper)
