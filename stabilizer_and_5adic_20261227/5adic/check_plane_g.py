"""<worker-node>. Checks for the resultant in HARMONIC.md, using exact polynomials only."""
import sympy as S
from itertools import product
import sys
if not __debug__:raise RuntimeError('assertions required')
x,y=S.symbols('x y')
def form(L):
    return S.expand(sum(L[j-1]*L[(j+1)%5]*S.prod(L[i]for i in range(5)if i!=j).subs(x,y)for j in range(5)))
def flip(P):return P.subs({x:y,y:x},simultaneous=True)
def generic(tamper):
    L=[x+1,3*x+4,1-x,3*x-2,-6*x-4]
    assert S.expand(sum(L))==0
    roots=[S.solve(j,x)[0]for j in L]
    assert len(set(roots))==5
    f=form(L);g=flip(f);a=S.Poly(f,y);b=S.Poly(g,y)
    assert (a.degree(),b.degree())==(4,2)
    syl=S.Matrix([[S.expand(h).coeff(y,j)for j in range(6)]for h in [f,y*f,g,y*g,y*y*g,y**3*g]])
    det=syl.det(method='domain-ge').expand()
    assert det==S.expand(S.resultant(f,g,y)) and S.degree(det,x)==20
    R=S.cancel(det/S.prod(L)**2)
    assert S.denom(R).is_Integer and S.degree(R,x)==10
    assert S.degree(f.subs(y,x),x)==6
    for j,t in enumerate(roots):
        assert syl.subs(x,t).rank()<=4
        assert S.expand(f.subs({x:t,y:t}))!=0
        for h in [-1,1]:
            p=roots[(j+h)%5]
            assert f.subs({x:t,y:p})==g.subs({x:t,y:p})==0
    assert not S.rem(det,S.prod(L)**2,x)
    print('PASS rational sample, Sylvester degree 20, ten extraneous roots with multiplicity, residual degree 10')
    if tamper:
        assert S.rem(det,S.prod(L)**3,x)
        assert any(f.subs({x:roots[j],y:roots[(j+2)%5]})!=0 for j in range(5))
        print('REJECT cubic multiplicity and non-neighbor substitution')
def exceptional():
    # The cyclic plane gives a nonzero common (2,2) factor. Do not silently divide by a zero resultant.
    q=(1+S.sqrt(5))/2
    L=[S.Integer(1),(q-1)/2+x,-q/2+(q-1)*x,-q/2-(q-1)*x,(q-1)/2-x]
    assert S.expand(sum(L))==0
    f=form(L);g=flip(f)
    d=S.gcd(f,g,extension=S.sqrt(5))
    assert (S.degree(d,x),S.degree(d,y))==(2,2) and S.expand(d-flip(d))==0
    z=S.cancel(f/d,extension=S.sqrt(5))
    assert x not in z.free_symbols and S.degree(z,y)==2
    print('PASS cyclic sample exceptional symmetric bidegree (2,2); resultant vanishes')
if __name__=='__main__':
    generic('--tamper'in sys.argv);exceptional();print('PLANE G PASS')

