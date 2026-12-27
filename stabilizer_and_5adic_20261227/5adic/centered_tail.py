"""<worker-node>. Rerun the centered checks, then eliminate the two real column ratios."""
import sys
import sympy as S
from check_centered import run
if not __debug__:raise RuntimeError("assertions required")
def tail(tamper):
    # x,y are actual coefficients. X,Y,U,V represent their conjugate-side counterparts.
    A,C,D,F,x,y,X,Y,U,V,M=S.symbols('A C D F x y X Y U V M')
    g=[y*D,x*A,M,x*C,y*F]
    gb=[Y*D,X*A,S.Symbol('Mb'),X*C,Y*F]
    kb=[V*D,U*A,S.Symbol('Nb'),U*C,V*F]
    L=[g[j-1]*g[(j+1)%5] for j in range(5)]
    R=[gb[j]*kb[j]for j in range(5)]
    a=S.cancel((L[0]*R[4]-L[4]*R[0])/(x*y*Y*V))
    b=S.cancel((L[1]*R[3]-L[3]*R[1])/(X*y*U*M))
    assert a==A*F**3-C*D**3 and b==D*C**2-F*A**2
    h=S.resultant(a,b,C)
    assert S.expand(h-D*F*A**2*(F**5-D**5))==0
    z=S.symbols('z')
    assert S.Poly(z**4+z**3+z**2+z+1,z).count_roots(-S.oo,S.oo)==0
    if tamper:
        assert S.expand(h-D*F*A**2*(F**5+D**5))!=0
        assert S.cancel((L[0]*R[4]+L[4]*R[0])/(x*y*Y*V))!=a
        print('REJECT changed fifth-power sign and swapped elimination sign')
    print('PASS projected real ratio equations, resultant and unique real fifth root')
if __name__=='__main__':
    bad='--tamper'in sys.argv
    run(bad);tail(bad);print('CENTERED FULL PASS')
