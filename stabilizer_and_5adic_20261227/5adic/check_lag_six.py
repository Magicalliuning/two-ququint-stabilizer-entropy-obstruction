"""Short exact <worker-node> checks of the lag-six interpolation argument in TWO_LAGS.md."""
import sympy as S
import sys
from itertools import combinations
if not __debug__:raise RuntimeError("assertions required")
def main(tamper):
    s,t=S.symbols('s t')
    r=[-7,-3,2,5,13]
    mu=[2,-5,4,3,17]
    M=S.Matrix([mu,[a*b for a,b in zip(mu,r)]])
    D=S.Matrix([list(v) for v in M.nullspace()])
    assert D.shape==(3,5) and D*M.T==S.zeros(3,2)
    w=S.Matrix([mu[j]*S.prod(s-x for i,x in enumerate(r)if j!=i)for j in range(5)])
    u=(D*w).applyfunc(S.expand)
    assert max(S.degree(e,s)for e in u)==2
    C=S.Matrix([[e.coeff(s,i)for i in range(3)]for e in u])
    assert C.det()!=0
    for v in combinations(r,3):
        assert S.Matrix.hstack(*(u.subs(s,a)for a in v)).det()!=0
    # A complementary three-space inside the zero-sum hyperplane.
    H=S.Matrix([[1,0,0],[0,1,0],[0,0,1],[0,0,0],[-1,-1,-1]])
    V=(H*(D*H).inv()*u).applyfunc(S.expand)
    assert S.expand(sum(V))==0 and (D*V-u).applyfunc(S.expand)==S.zeros(3,1)
    Z=[S.expand((s-a)*v)for a,v in zip(r,V)]
    assert max(S.degree(z,s)for z in Z)==3 and S.gcd_list(Z,s)==1
    print('PASS symbolic quotient degree two, lift and five base-point-free cubics on a rational example')
    P=list(map(S.sympify,[-2,0,3,4+S.I,4-S.I,7]))
    d=[S.prod(a-b for b in P if b!=a)for a in P]
    for deg in range(6):
        assert S.simplify(sum(a**deg/b for a,b in zip(P,d)))==int(deg==5)
    # Six pairs (t,s): test the right nullspace of [1,t,t^2,s,st,st^2].
    def interp(T):return S.Matrix([[1,t,t*t,s,s*t,s*t*t]for t,s in T])
    A=interp([(a,1/(a-9))for a in P])
    B=interp([(a,a*a+a+17)for a in P])
    assert A.rank()==4 and B.rank()==5
    assert B*S.Matrix([-17,-1,-1,1,0,0])==S.zeros(6,1)
    assert S.degree((t*t+t+17)**2+(t*t+t+17)+17-t,t)==4
    print('PASS six-node Lagrange identities, bidegree (2,1) kernel and quadratic composition')
    p=s+2;q=3*s-1
    z=S.symbols('z:12')
    F=[sum(z[4*j+k]*s**k for k in range(4)) for j in range(3)]
    L=[S.expand(g.subs(s,a)) for a in P[:5]for g in (q*F[0]-p*F[1],q*F[1]-p*F[2])]
    M=S.linear_eq_to_matrix(L,z)[0]
    assert M.rank()==10
    for h in [1,s]:
        vec=S.Matrix([S.expand(h*g).coeff(s,k) for g in [p*p,p*q,q*q]for k in range(4)])
        assert M*vec==S.zeros(10,1)
    print('PASS five Möbius matches force a common linear factor in the sample')
    if tamper:
        assert M[:8,:].rank()==8
        bad=(D*(w+S.Matrix([s**4,0,0,0,0]))).applyfunc(S.expand)
        assert max(S.degree(e,s)for e in bad)==4
        assert interp([(a,b) for a,b in zip(range(6),[2,4,5,1,0,3])]).det()!=0
        assert S.simplify(sum(a**5/b for a,b in zip(P,d)))!=0
        print('REJECT four instead of five matches, wrong leading term, arbitrary pairs and fifth Lagrange moment')
    print('SIX DIRECTIONS PASS')
if __name__=='__main__':main('--tamper' in sys.argv)
