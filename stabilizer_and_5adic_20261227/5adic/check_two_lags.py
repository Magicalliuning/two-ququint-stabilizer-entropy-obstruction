"""<worker-node> only. Exact identities for TWO_LAGS.md. The general dimension and conic arguments are by hand."""
import sys
from itertools import permutations,combinations
import sympy as S
from check_plane_g import x,y,form,flip
if not __debug__:raise RuntimeError('assertions required')

def adjacent(tamper):
    A=S.symbols('A:5')
    C=S.symbols('C:5')
    for d in range(1,5):
        g=[C[j]*A[(j+d)%5] for j in range(5)]
        k=[C[(j+2*d)%5]*A[(j-d)%5] for j in range(5)]
        h=[A[j]*C[(j+d)%5] for j in range(5)]
        l=[A[(j+2*d)%5]*C[(j-d)%5] for j in range(5)]
        for j in range(5):
            assert g[j-d]*g[(j+d)%5]==h[j]*l[j]
            assert k[(j-2*d)%5]*k[(j+2*d)%5]==g[j]*l[j]
            if tamper:
                assert g[j-d]*g[(j+d)%5]!=g[j]*l[j]
                assert k[(j-2*d)%5]*k[(j+2*d)%5]!=h[j]*l[j]
    print('PASS both lag products, all 20 indices as identities in ten independent variables')
    if tamper:print('REJECT wrong conjugation in both product identities')

def direction(tamper):
    L=[x+1,3*x+4,1-x,3*x-2,-6*x-4]
    f=form(L)
    r=S.resultant(f,flip(f),y)
    D=f.subs(y,x)
    q,rem=S.div(r,D*S.prod(L)**2,x)
    assert rem==0 and S.degree(q,x)==4 and S.degree(D,x)==6
    assert S.degree(S.gcd(D,S.prod(L)),x)==0
    assert S.degree(S.gcd(q,D),x)==0
    print('PASS degree 20 = 10 forced + 6 diagonal + 4 residual for the rational plane')
    if tamper:
        assert S.rem(r,D**2,x)!=0
        assert S.rem(r,(D+1)*S.prod(L)**2,x)!=0
        print('REJECT second diagonal factor and shifted diagonal')
    allowed=[p for p in permutations(range(5)) if all((p[j]-j)%5 in (1,4) for j in range(5))]
    assert set(allowed)=={tuple((i+s)%5 for i in range(5))for s in (-1,1)}
    assert all(any(p[p[j]]!=j for j in range(5)) for p in allowed)
    print('PASS all 120 permutations, two neighbor permutations, no involution')

def conic(tamper):
    a,b=S.symbols('a b')
    h=a*b*(a-b)/(a-1)
    c=b+a*b-a-h
    Q=x*x*y*y-b*x*y*(x+y)+c*x*y+h*(x+y-1)
    assert S.expand(Q-flip(Q))==0
    # Homogeneous t_j = infinity,0,1,a,b. The leading coefficient in y evaluates at infinity.
    L=[S.Integer(1),x,x-1,x-a,x-b]
    w=[1,h,1-b,a*(a-b),-b*(a-b)*(b-1)/(a-1)]
    for j,t in enumerate([S.oo,0,1,a,b]):
        f=S.expand(Q).coeff(y,2) if j==0 else Q.subs(y,t)
        assert S.cancel(f-w[j]*L[j-1]*L[(j+1)%5])==0
    q=Q.subs(y,x)
    assert S.cancel(q-x*x*((b-x)**2-(b-1)*(b-a))+h*(x-1)**2)==0
    print('PASS symbolic symmetric conic and five edge restrictions over Q(a,b)')
    s=S.symbols('s')
    v=1-1/x
    P=x*x+(1-2*s-s*s)*x+s*s
    A=(b-x+s*v)**2+(b-1)*b*v*v-(b-1)**2
    assert S.cancel(A.subs(b,s*s)-(x-s*s)*(x-1)*P/x**2)==0
    assert S.expand(P.subs(x,1)-2*(1-s))==0
    assert S.expand(P.subs(x,s*s)-2*s*s*(1-s))==0
    J=(b-x)**2/(b-a)+b*v*v/(a-1)-(b-x+s*v)**2/(b-1)
    gap=((a-1)*(b-x)-(b-a)*s*v)**2/((b-a)*(a-1)*(b-1))
    assert S.cancel((J-gap).subs(b,s*s))==0
    print('PASS diagonal positivity identities, weighted square and both endpoints')
    if tamper:
        assert S.cancel((A.subs(b,s*s)-(x-s*s)*(x-1)*(P+1)/x**2))!=0
        assert q.subs({a:3,b:2,x:0})<0
        assert q.subs({a:3,b:2,x:1})>0
        print('REJECT changed factor and dropping cyclic-order assumption')
    # Independently parameterize a conic by lines through the point (0,0) in (x+y,xy)
    # after moving the origin to the edge (0,1). Use the rational sample a=3,b=2.
    T,U,z=S.symbols('T U z')
    H=(U**2-b*U*T+c*U+h*(T-1)).subs({a:3,b:2})
    Z=S.cancel(H.subs({T:1+z,U:y*z})/z)
    z1=S.cancel(-Z.subs(z,0)/Z.coeff(z,1))
    t1=S.cancel(1+z1);u1=S.cancel(y*z1)
    assert S.cancel(H.subs({T:t1,U:u1}))==0
    den=S.lcm(S.denom(t1),S.denom(u1))
    V=[S.cancel(den*j) for j in [1,u1,u1-t1+1,u1-3*t1+9,u1-2*t1+4]]
    # Homogenize so that a possible root at infinity gets counted.
    R=S.symbols('R')
    F=[S.cancel(j.subs(y,y/R)*R**2) for j in V]
    E=[S.gcd(F[j-1],F[j]) for j in range(5)]
    for j in range(5):
        assert S.Poly(E[j],y,R).total_degree()==1
        assert S.cancel(F[j]/(E[j]*E[(j+1)%5])).is_Rational
    assert all(S.Poly(S.gcd(E[j],E[k]),y,R).total_degree()==0 for j,k in combinations(range(5),2))
    if tamper:assert not S.cancel(F[0]/(E[0]*E[2])).is_Rational
    print('PASS five edge factors on a rational parameterization, including infinity')
    if tamper:print('REJECT non-neighbor factor')
if __name__=='__main__':
    tamper='--tamper' in sys.argv
    adjacent(tamper);direction(tamper);conic(tamper)
    print('TWO LAGS PASS')
