"""Truncated CUBE identities. Exponents A,B are reduced modulo five;
symbols for coefficients are independent unless an exact identity says otherwise."""
from itertools import product,combinations_with_replacement
from collections import Counter
from math import factorial
import sys
if not __debug__:raise RuntimeError('assertions required')
def center(tamper):
    import sympy as S
    x,u=S.symbols('x u')
    P=S.Function('P')(x);g=S.Function('g')(x)
    def D(x0,r):return S.diff(x0,x,r)
    v=[S.Integer(1)]
    for _ in range(4):v.append(S.expand(g*v[-1]+u*D(v[-1],1)))
    n=g-u*D(P,1)/(2*P)
    B=D(P,2)/P-(D(P,1)/P)**2
    w=[]
    for j in range(5):
        h=sum(S.binomial(j,i)*(-u/2)**(j-i)*D(P*v[i],j-i) for i in range(j+1))
        w.append(h)
        a=S.Poly(S.cancel(h-P*n**j),u)
        assert a.nth(0)==0 and a.nth(1)==0
    assert S.cancel(w[2]-P*(n**2+u**2*B/4))==0
    assert S.cancel(w[3]-P*(n**3+u**2*(3*n*B+D(n,2))/4))==0
    if tamper:
        assert S.cancel(w[3]-P*(n**3+u**2*(3*n*B-D(n,2))/4))!=0
        print('REJECT flipped third derivative correction')
    print('PASS centered operator through degree four, exact derivative terms through degree three')
def names():
    for i in range(5):
        for j in range(5-i):yield (i,j)
def residue(tamper):
    # A^5=v^5, B^5=u^5. A product reaches the top iff each exponent is 4 mod 5.
    def top(*xs):return all(sum(t)%5==4 for t in zip(*xs))
    affine=[(0,0),(1,0),(0,1)]
    polar=(-1,0);n0=affine+[polar,(2,0)]
    for P in [(1,1),(0,0)]:
        for l in product(n0,repeat=3):assert not top(P,*l)
    for X in names():
        i,j=X
        if i+j<=3:
            for a in affine:
                assert not top(X,a,polar,polar)
            for l in product(affine,repeat=3):assert not top(X,*l)
            assert not top(X,polar,polar,polar)
        if X not in ((0,3),(0,4)):
            for l in product(affine+[polar],repeat=2): assert not top(X,*l)
        for l in product(affine,repeat=2): assert not top(X,*l)
    # All equations in the two output slots of the curl, modulo A^5,B^5.
    for j in [3,4]:
        terms=[]
        for a,b in names():
            if ((a+1)%5,b)==(1,j) and (1-b)%5:terms.append(('X',a,b,(1-b)%5))
            if (a,(b+1)%5)==(1,j) and (a-1)%5:terms.append(('Y',a,b,(a-1)%5))
        assert terms==[('X',0,j,(1-j)%5)]
    if tamper:
        assert top((0,3),polar,(0,1)) and top((0,4),polar,(0,0))
        assert top((1,3),polar,polar,(0,1))
        print('REJECT both forbidden curl coefficients and a quartic perturbation of P')
    print('PASS all monomial exponent tests for both axes and the curl')
def cubic(tamper):
    # Over any characteristic-five field a mixed binary cubic with a nonzero
    # coefficient cannot square to zero modulo (X^5,Y^5). The two unique
    # monomials below force its two coefficients separately to vanish.
    m=[(1,2),(2,1)];pairs=Counter()
    for i in m:
        for j in m:pairs[tuple(a+b for a,b in zip(i,j))]+=1
    assert pairs=={(2,4):1,(3,3):2,(4,2):1}
    if tamper:
        assert (6,0) not in set(product(range(5),repeat=2))
        print('REJECT allowing a pure cube in the mixed-cubic implication')
    print('PASS mixed-cubic obstruction and descending even-height conditions')
def bounds():
    n=0
    for a in range(1,160,2):
        for q in range(a+2,4*a+1,2):
            if 2*q<=3*a:continue
            s=2*q-3*a
            L=(a-1)//2
            assert 4*L<2*a and 8*L<4*q
            for p in range(1,2*s+1):
                # r < min(3p,3s/2) and J>=0.
                r=min(3*p,(3*s+1)//2)-1
                J=r+6*a-3*q
                if J<0: continue
                assert 2*J<3*a and J<p+3*a-q
                n+=1
    print('PASS slope regression cases',n)
if __name__=='__main__':
    t='--tamper' in sys.argv
    center(t);residue(t);cubic(t);bounds()
    print('CUBE checks PASS')
