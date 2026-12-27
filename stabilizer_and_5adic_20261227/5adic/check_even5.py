if not __debug__: raise RuntimeError('run without -O')
"""Finite identities and the two enlarged rank-15 sign systems for EVEN5.md."""
import argparse
from check_adic5 import ring,poly
from check_layers import run,top,F,cases

def small(tamper):
    x,y,k,m,n,a,b,c,u,v=ring(2,8)
    # q=2, a=2, linear numerator, P=1+C X^2
    P=1+c*x**2
    L=a*x+b*y
    S=L**2*P**4+L**2*c*x**2
    assert not any(i+j==4 for i,j,*_ in S)
    # q=3, a=1. Repeated-root denominator, closedness.
    P=(1+k*x)**2
    h=1+k*x
    M=m*x+n*x**2+a*y-3*k*b*y**2
    N=M*h**3
    V=(a*x+b*y)*h**4
    assert N.diff(1)==V.diff(0)
    assert (M**2*h**3).coeff(3,4)==4*k**5*b**2
    assert (M**2*h**3).coeff(4,4)==poly(0)
    assert N.coeff(4,0)==m*k**3+3*n*k**2
    assert (a*x*h**4).coeff(4,0)==-a*k**3
    # Detecting the derivative coefficient through the fifth layer.
    assert (4*4+3)%5 and (4*4+5)%5 and 4*4+2*3>4*4+5
    # Univariate N, [X^4]N=[X^4]N^2=0.
    R=a*x+b*x**2+c*x**3
    assert (R**2).coeff(4,0)==b**2+2*a*c
    assert (R*(1+u*x+v*x**2)).coeff(3,0)==c+b*u+a*v
    assert (R*(1+u*x+v*x**2)).coeff(4,0)==u*c+v*b
    r=3*u
    assert -3*r**2+u*r+3*u*r==poly(0)
    assert u**2-4*(3*u*r)==poly(0)
    print('PASS q=2,3 closedness, Y^4 term, distinct-root discriminant, cyclic budgets')
    if tamper:
        assert (M**2*h**3).coeff(3,4) and not (M**2*h**3).coeff(4,4)
        assert (4*4+4)%5==0
        print('REJECT wrong b^2 test at X^4Y^4 and ignoring the possible t^20 constant')
    # At a=2, M=m+nX^2, [X^4] quadratic modulation.
    P=1+c*x**2
    M=m+n*x**2
    Q=P.diff(0).diff(0)+(4*M**2-P.diff(0)**2)*P**4
    assert Q.coeff(4,0)==4*((n-c*m)**2+c**3)
    Q0=1-k**2*x**2
    G=(m-k)+k*(1+k*x)**4
    assert G*Q0==m-k**2*(m-k)*x**2-k**2*x
    assert G.coeff(4,0)==k**5
    if tamper:assert Q.coeff(4,0)!=4*((n-c*m)**2-c**3)
    print('PASS a=2 factor forced, opposite sign rejected' if tamper else 'PASS a=2 factor forced')

def finalpoles(tamper):
    lo=(0,3,3,3,4)
    survivors={F('5/3'):'40',F('3/2'):'41',F('7/5'):'42'}
    count=0
    for r in cases(5):
        if r>=2:continue
        count+=1
        B,b=run(5,r,lo,N=0,lead='late2')
        head=top(B)
        assert not B.left and head.pop((1,0))==B.ctx.constant(1)
        if r not in survivors:
            assert not head
            continue
        ij=survivors[r]
        assert list(head)==[tuple(map(int,ij))]
        nonzero=['w0_'+ij,'w%d_00'%(2*r.denominator-r.numerator)]
        try:
            B,build=run(5,r,lo,units=nonzero,lead='late2')
        except ValueError as err:
            assert err.args[0][0]=='infeasible' and r in [F('3/2'),F('7/5')]
            print('PASS',r,'nonzero constant contradiction',err)
            continue
        assert r==F('5/3')
        a,c,q,p,s=[B.vals[x] for x in [(0,4,0),(1,0,0),(3,0,1),(7,0,3),(5,0,2)]]
        rows={key:f for f,key in B.left}
        f,g,h=[rows[key] for key in [(5,1,0,3,2),(7,0,1,4,2),(9,1,0,3,4)]]
        T=build(10)[0,0,0,4]
        assert T and c*h+q*g-2*s*f==a*T
        if tamper:assert c*h+q*g+2*s*f!=a*T
        print('PASS 5/3 weighted transverse identity, three rows; Y^4 coefficient zero')
    print('PASS all',count,'slopes below two with a constant of valuation 2')
def enlarged(tamper):
    import check_flow as fl
    for b in [(1,-1,-1),(1,1,-1)]:
        neg=tuple(i for i,(x,y) in enumerate(fl.V) if (1-x**4+x*x*b[min(y,5-y)])%5==4)
        assert len(neg)==5
        print('enlarged rank-15 sign type',b,neg)
        fl.derive(neg,255,tamper,extra_y4=True)
    print('PASS both enlarged sign tests')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--tamper',action='store_true');ap.add_argument('--skip-flow',action='store_true')
    args=ap.parse_args()
    small(args.tamper);finalpoles(args.tamper)
    if not args.skip_flow:enlarged(args.tamper)
    print('EVEN5 finite algebra PASS')

