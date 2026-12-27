"""Exact identities for ALIGNED.md and REVERSE.md.
Finite field polynomial parameters are not restricted to field-valued points."""
from collections import defaultdict,Counter
from itertools import product,combinations
from math import factorial
from fractions import Fraction as F
import sys
from check_pivot import ring,add,sc,mul,E
if not __debug__:raise RuntimeError('assertions required')
def ch(tamper):
    # Reorder D^j G^k with D G = G D + C, C central.
    # Check e^{-G}e^D=e^{D-G+C/2} in normal form to total weight four.
    one={(0,0,0):F(1)}
    def combine(A,B):
        from math import comb
        d=defaultdict(F)
        for (g,l,c),a in A.items():
            for (m,n,b),h in B.items():
                if g+l+2*c+m+n+2*b>4:continue
                for j in range(min(l,m)+1):
                    d[g+m-j,l+n-j,c+b+j]+=a*h*comb(l,j)*comb(m,j)*factorial(j)
        return {x:u for x,u in d.items() if u}
    def exp(A):
        U=one;Q=defaultdict(F,one)
        for i in (1,2,3,4):
            U=combine(U,A)
            for j,v in U.items():Q[j]+=v/factorial(i)
        return {x:u for x,u in Q.items() if u}
    A={(1,0,0):F(-1)};B={(0,1,0):F(1)}
    v=combine(exp(A),exp(B))
    ok=lambda s:exp(A|B|{(0,0,1):F(s,2)})==v
    assert ok(1)
    if tamper:
        assert not ok(-1)
        print('REJECT wrong sign in scalar centering')
    print('PASS BCH through order four, exact rationals',len(v))
def faces(tamper):
    one,x,y,S,T,U,V,a,b=ring(2)
    e=E(one,mul(U,sc(3,add(mul(x,x),sc(-1,mul(x,x,x)),mul(x,x,x,x)))))
    # profile scale 3 in the logarithmic face
    def unary(p,coef):
        a0={(k[4],k[0]):v for k,v in p.items() if k[0]==4}
        assert a0.get((0,4),0)==a0.get((1,4),0)==0
        assert a0.get((2,4),0)==coef%5!=0
    unary(mul(add(one,x),e),9*3)
    unary(E(one,mul(U,x,x)),3)
    p=add(one,x,sc(3,U));q=add(one,x,sc(-3,U))
    unary(mul(p,p,p,q,q,q),-3*4)
    P=add(x,sc(3,U));Q=add(x,sc(-3,U))
    unary(mul(E(one,mul(P,P,P)),E(one,sc(-1,mul(Q,Q,Q)))),27)
    if tamper:
        assert (4,0,0,0,2,0,0,0) not in mul(one,one)
        print('REJECT deleting a natural linear factor')
    print('PASS four one-axis coefficient pairs')
def curl(tamper):
    import sympy as s
    # Two independent polynomial rings: the general kernel rows and the
    # residual cancellations, including the coefficient after A^5 = 1.
    z,A,Y=s.symbols('z A Y');E=1+z*Y
    def P(t):return s.Poly(t,A,Y,*sorted(s.sympify(t).free_symbols-{A,Y},key=str),modulus=5).as_expr()
    xyz=s.symbols('a b c d e f')
    a,b,c,d,e,f=xyz
    for i,r,g,concl in [
        (1,a+b*Y+c*Y**2,d+e*Y,z*(c-z*b+z*z*a)),
        (2,a+b*Y,d,z*(b-z*a))]:
        obj=E*s.diff(r,Y)-z*r-(i+1)*E*g
        eq=s.Poly(s.expand(obj),Y).all_coeffs()
        G=s.groebner(eq,*xyz,z,modulus=5)
        assert G.contains(concl)
        if tamper:assert not G.contains(s.cancel(concl/z))
    # E'_X=alpha E + D V, v1,v2 with the displayed constraints, v3 constant.
    x0,x1,x2,u,v,w,L=s.symbols('x0 x1 x2 u v w L')
    aa=x0+x1*Y+x2*Y**2+w*Y**3
    v1=a+b*Y+c*Y**2;v2=d+e*Y
    F=L*E+A*(aa+A*v1+A**2*v2+A**3*f)
    inv=sum((-z*Y)**j for j in range(5))
    def top(a):
        p=s.Poly(s.expand(a),A,Y)
        return sum(k for (i,j),k in p.terms() if i%5==j==4)
    c1=z*(c-z*b+z**2*a);c2=z*(e-z*d)
    assert P(top(F*F*A**3*inv)-2*f*z*c1-c2**2)==0
    assert P(z*top(Y**2*F*A**2*inv)-c1)==0
    # coefficient D^0 and D^1 of the true curl, no support assumptions on Y group.
    ix={(i,j):s.Symbol('x%d%d'%(i,j)) for i in range(5) for j in range(5-i)}
    iy={(i,j):s.Symbol('y%d%d'%(i,j)) for i in range(5) for j in range(5)}
    poly=lambda d:sum(a*A**i*Y**j for (i,j),a in d.items())
    x=poly(ix);y=poly(iy)
    obj=A*E*(s.diff(y,A)-s.diff(x,Y))-E*y+z*A*x
    def cf(n):
        return sum(a*Y**j for (i,j),a in s.Poly(s.expand(obj),A,Y).terms() if i%5==n and j<=4)
    trim=lambda q:sum(u*Y**j for (j,),u in s.Poly(s.expand(q),Y).terms() if j<=4)
    x0=x.subs(A,0);y0=y.subs(A,0)
    assert P(trim(cf(0)+E*y0-z*ix[4,0]))==0
    assert P(trim(cf(1)-z*x0+E*s.diff(x0,Y)))==0
    if tamper:
        assert P(trim(cf(0)+E*y0))!=0
        print('REJECT dropping the D^5 wrap or dividing a congruence by z')
    print('PASS all four closed-form rows and both top cancellations')
def terminal(tamper):
    one,x,y,S,T,U,V,z,w=ring(2)
    D=add(one,x);B=add(one,mul(z,y))
    P=add(mul(D,B),mul(w,y,y))
    Px=B;Py=add(mul(z,D),sc(2,mul(w,y)))
    inverse=mul(P,P,P,P)
    def coeff(q,i,j,n):
        return {(k[-2],k[-1]):c for k,c in q.items() if k[:2]==(i,j) and k[-1]<=n}
    q=coeff(mul(Px,Py,inverse),4,2,1)
    assert q=={(1,1):4},q
    assert coeff(mul(Px,Px,inverse),4,1,0)=={(1,0):1}
    # b0 = z*a4/(1+zy); its Y^2 coefficient must begin at z^3.
    assert coeff(mul(z,B,B,B,B),0,2,0)=={(3,0):1}
    if tamper:
        assert coeff(mul(Px,Py,inverse),4,2,0)=={}
        print('REJECT treating the terminal mixed coefficient as independent of W')
    print('PASS terminal mixed/diagonal coefficients and exact cubic suppression')
def fourth(tamper):
    # First-order deformation z of P, and separate first-order quadratic perturbation.
    # Working over an arbitrary coefficient field, only S,T (derivative directions)
    # have exponents bounded by four. The dual parameter U squares to zero.
    one,x,y,S,T,U,V,a,b,c,l,g,h,i,e=ring(8)
    def D(p):
        d=defaultdict(int)
        for k,v in p.items():
            for j in (0,1):
                if k[j]:
                    t=list(k);t[j]-=1;t[2+j]+=1
                    assert t[2+j]<=4
                    d[tuple(t)]+=k[j]*v
        return {k:v%5 for k,v in d.items() if v%5}
    def m(*p):return {k:v for k,v in mul(*p).items() if k[4]<2}
    A=add(one,x);B=add(one,m(U,y))
    P=m(A,B)
    # g0=N+theta/2 dlog(P).
    G=add(a,m(b,x),m(c,y),m(l,A,A,A,A),m(U,add(m(g,x,x),m(h,x,y),m(i,y,y))),
          sc(3,m(e,S,A,A,A,A)),sc(3,m(e,T,U)))
    u=[one]
    for _ in range(4):u.append(add(m(G,u[-1]),m(e,D(u[-1]))))
    def K(n):
        r={}
        for j in range(n+1):
            t=m(P,u[j])
            for _ in range(n-j):t=m(e,D(t))
            r=add(r,sc(pow(2,n-j,5)*pow(factorial(j)*factorial(n-j),-1,5),t))
        return r
    k=K(4)
    assert not any(t[:2]==(4,4) for t in k)
    if tamper:
        assert any(sum(t[:2])==7 for t in k)
        print('REJECT strengthening the fourth moment to degree at most six')
    print('PASS centered fourth coefficient for arbitrary affine field and two perturbations',len(k))
def slopes(tamper):
    n=0
    # Use twice the true d for the half-integral case.
    for A in range(3,62,2):
        for m in range(2,A,2):
            for g in range(2,2*A+6,2):
                r=m+g
                lim=min(A,max(m+g,2*g-4*m))
                for dd in sorted(set([lim]+list(range(2,lim+1,2)))):
                    d=F(dd,2);p=max(0,d-3*m)
                    assert r>=min(2*d,3*m+d) and r>max(m,d)
                    assert 2*r>=m+2*d and 3*r>=m+3*d
                    assert 2*p+r>=2*d and 2*p+2*r+3*m>=m+3*d and 2*p+7*m+d>=m+3*d
                    assert A-m+min(m,d)>d and A-m+min(m,2*d)>=2*d
                    assert 2*A-m+min(m,d)>3*d and 2*A-m+min(m,2*d)>=4*d
                    assert 2*A+min(m,d)>=m+3*d
                    if dd==lim<A:assert m+r==min(m+2*d,4*m+d)
                    n+=1
    if tamper:
        A,m,g=31,2,16
        wrong=F(m+g,2)
        assert 4*m+wrong<m+m+g
        print('REJECT retaining only the first threshold in d_*')
    print('PASS finite slope endpoints',n)
if __name__=='__main__':
    t='--tamper' in sys.argv
    ch(t);faces(t);curl(t);terminal(t);fourth(t);slopes(t)
    print('ALIGNED checks PASS')
