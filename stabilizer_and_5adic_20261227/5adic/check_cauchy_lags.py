"""<worker-node>. Exact polynomial cross-checks for the rank formula in TWO_LAGS.md."""
import sympy as S
import sys
from itertools import combinations
from check_plane_g import x,y,form
if not __debug__:raise RuntimeError("assertions required")

def symbolic(tamper):
    r,s,z,A,B,C=S.symbols('r s z A B C')
    Q=A*r*r+B*r+C
    rem=S.expand((Q-Q.subs(r,s))+(s-r)*(A*(r+s)+B))
    assert rem==0
    if tamper:assert S.expand((Q-Q.subs(r,s))-(s-r)*(A*(r+s)+B))!=0
    # Cauchy columns, modulo the span of 1 and r. Clear all simple denominators.
    u,v,w=S.symbols('u v w')
    for h in (1,2,3):
        poles=[u,v,w][:h]
        d=S.prod(t-r for t in poles)
        M=[d,r*d]+[S.prod(t-r for t in poles if t!=p)for p in poles]
        rows=S.Matrix([[S.expand(f).coeff(r,i)for i in range(h+2)]for f in M])
        vand=S.prod(b-a for a,b in combinations(poles,2))
        assert S.cancel(rows.det()/vand) in [1,-1]
        if tamper and h>=2:assert rows.det().subs(v,u)==0
        print('PASS symbolic cleared coefficients for',h,'poles, determinant',S.factor(rows.det()))
    if tamper:print('REJECT repeated poles and reversed divided-difference sign')
def rational(tamper):
    L=[x+1,3*x+4,1-x,3*x-2,-6*x-4]
    p=[f.coeff(x,1)for f in L]
    r=[-f.subs(x,0)/c for f,c in zip(L,p)]
    M=[1,x+y,x*y,x*x+y*y,x*y*(x+y),x*x*y*y]
    rows=S.Matrix([[S.sympify(f).subs({x:r[i-1],y:r[i]})for f in M]for i in range(5)])
    assert rows.rank()==5
    Q=S.expand(sum(f*c for f,c in zip(M,rows.nullspace()[0])))
    assert S.degree(Q,y)==2
    mu=[]
    for j in range(5):
        q=S.cancel(L[j-1]*L[(j+1)%5]/(p[j]*Q.subs(y,r[j])))
        assert q.is_Rational and q
        mu.append(q)
    assert sum(mu)!=0 or sum(m*t for m,t in zip(mu,r))!=0
    f=form(L)
    assert S.cancel(f/S.prod(l.subs(x,y)for l in L)-sum(m*Q.subs(y,a)/(y-a)for m,a in zip(mu,r)))==0
    # Three distinct off-conic points including a conjugate pair.
    pts=[(S.I,-S.I),(-S.I,S.I),(2,2)]
    data=[]
    for t,s in pts:
        assert Q.subs({x:t,y:s})!=0
        v=[S.cancel(L[j-1].subs(x,t)*L[(j+1)%5].subs(x,t)/L[j].subs(x,s))for j in range(5)]
        data.append(v)
        A=Q.coeff(y,2).subs(x,t);B=Q.coeff(y,1).subs(x,t)
        for j in range(5):
            assert S.cancel(v[j]-mu[j]*(Q.subs({x:t,y:s})/(s-r[j])-A*(s+r[j])-B))==0
    mat=S.Matrix([mu,[a*b for a,b in zip(mu,r)]]+data)
    assert mat.rank()==5
    if tamper:
        assert S.Matrix([mu,list(mat.row(1)),data[0],data[0],data[2]]).rank()==4
        assert S.cancel(L[4]*L[1]-p[0]*mu[0]*Q.subs(y,r[1]))!=0
        print('REJECT duplicate column and wrong point of evaluation')
    print('PASS rational pentagon, Q interpolation and direct full rank in the quotient')
if __name__=='__main__':
    symbolic('--tamper' in sys.argv);rational('--tamper' in sys.argv)
    print('CAUCHY LAGS PASS')
