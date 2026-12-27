"""Axis flag of the higher residue coefficients in AXIS.md.
Direct checks on five GL2-orbits from check_flow, and on exceptional directions
over F_25.  Integer slope regression is auxiliary, not a cap on the theorem.
"""
from check_flow import representatives,V,rep
from itertools import product
from collections import Counter
from flint import fq_default_ctx
import sys
if not __debug__:raise RuntimeError('assertions required')
def ind(x):
    return [1-x**4,4*x**3,-6*x*x,4*x,-1]
def signs(tamper):
    k=fq_default_ctx(5,2,'x')
    h=k.gen();zero=k(0)
    allv=[k(i)+h*j for i,j in product(range(5),repeat=2)]
    lines=[(s,k(1)) for s in allv]+[(k(1),zero)]
    assert len(set(map(str,allv)))==25
    success=0;alllines=0
    for t,n in representatives():
        d=[(x,y,-1 if V.index(rep(x,y)) in t else 1) for x,y in product(range(5),repeat=2)]
        A,B,C=[sum(x**i*y**(2-i)*z for x,y,z in d)%5 for i in (2,1,0)]
        w=pow((A*C-B*B)%5,-1,5)
        num=0
        for l,m in lines:
            if A*l*l+2*B*l*m+C*m*m!=zero:continue
            num+=1
            def cf(a,b,g):
                return sum(ind(x)[a]*ind(y)[b]*z*g(x,y) for x,y,z in d)
            cube=lambda x,y:(l*x+m*y)**3
            d1,d2=cf(3,4,cube),cf(4,3,cube)
            u,v=w*(d2*B-d1*C),w*(B*d1-A*d2)
            G=lambda x,y:cube(x,y)+u*x+v*y
            assert cf(3,4,G)==zero and cf(4,3,G)==zero
            p=[cf(j,5-j,G) for j in range(1,5)]
            keep=all(z==zero for z in p)
            assert keep==(n==60)
            print('orbit',n,'axis',l,m,'linear correction',u,v,'fifth',p)
            if keep:
                # fG=-G, so fG^2=-G^2 and it has a nonzero quartic.
                assert all((z+1)*G(x,y)==zero for x,y,z in d)
                assert any(cf(j,4-j,lambda x,y:G(x,y)**2)!=zero for j in range(5))
                assert all(cf(i,j,lambda x,y:G(x,y)**2)==zero for i,j in product(range(5),repeat=2) if i+j>4)
                success+=n
            if tamper:
                assert cf(3,4,lambda x,y:G(x,y)+x)!=zero or cf(4,3,lambda x,y:G(x,y)+x)!=zero
            alllines+=n
        assert num==2
    assert (alllines,success)==(1320,120)
    print('PASS all 1320 signed-table axes; 120 admit cubic, none pass second test')
    if tamper:print('REJECT changed linear correction and omission of the exceptional orbit')
def symbolic(tamper):
    # Equation 2 after eliminating U and C^2.
    import sympy as S
    A,B,C,D,T,W,R=S.symbols('A B C D T W R')
    L=2*C*(W*R-B*C)+D*(-W**2+B**2+D**2*(1-T**2))
    Z=2*C*W*R-2*B*R**2-4*B*D*W*T+D*(-W**2+D**2*(1-T**2))
    h4=C**2-R**2-2*D*W*T+2*B*D
    assert S.Poly(L-Z+2*B*h4, A,B,C,D,T,W,R,modulus=5).is_zero
    # Degree-four curl in centered A=X+v,B=Y+u coordinates.
    x,y,u,v=S.symbols('x y u v')
    P=1+u*x+v*y+x*y
    def trunc(g):
        a=S.Poly(S.expand(g),x,y)
        return sum(z*x**i*y**j for (i,j),z in a.terms() if i<5 and j<5)
    def curl(i,j):
        return S.Poly(trunc(P*(S.diff(j,x)-S.diff(i,y))-S.diff(P,x)*j+S.diff(P,y)*i),x,y,u,v,modulus=5)
    b=curl((x+v)**4,0)
    assert b.as_expr()==v**5 and curl(P*x**2,0).is_zero
    assert curl(y+u,0).as_expr()==u*v-1
    assert curl(0,x+v).as_expr()==1-u*v
    assert curl(x**3*y,0).coeff_monomial(x**4*y)==0
    assert curl(0,x**4).coeff_monomial(x**4*y)%5==3 and curl(0,x**3*y).coeff_monomial(x**3*y**2)%5==2
    if tamper:
        assert not S.Poly(L-Z-2*B*h4,B,C,D,T,W,R,modulus=5).is_zero
        assert not curl(x**2*y**2,0).is_zero
        print('REJECT sign in elimination and extraneous degree-four kernel term')
    print('PASS symbolic elimination and top-degree curl')
def slopes():
    # Doubled exponents permit half-integral sigma and E.
    tests=Counter()
    for sig in range(1,94,2):
        for H in range(1,94,2):
            top=sig+H
            for p in range(sig+1,top+1):
                r=4*sig-p
                if r<=p:continue
                t=p-sig;g=2*t;h=sig+3*t;s=2*sig
                assert p+s-r==g and r+s>h
                if h<=top:
                    assert r+g<=3*sig+H and h+g+r==s+2*p+g
                    assert r+top-h-s<top
                    assert r+top-h-p<=2*sig+H
                    if 4*min(r,h)-r<=top:
                        assert 2*min(r,h)-s<=top-h
                        assert 2*min(r,h)<=2*sig+H and 2*min(r,h)<=p+top
                        tests['late']+=1
                    tests['low']+=1
                tests['cubic']+=1
    print('PASS auxiliary range checks',dict(tests))
if __name__=='__main__':
    t='--tamper' in sys.argv
    signs(t);symbolic(t);slopes()
    print('AXIS finite checks PASS')
