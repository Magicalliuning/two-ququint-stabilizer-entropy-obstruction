if not __debug__: raise RuntimeError('run without -O')
"""Variable e estimates and formal coefficient tests for SLOPE.md."""
from itertools import product
import argparse
from check_adic5 import ring
from check_odd3 import exp

def qslice(tamper):
    x,y,s,t,u,a,b,c,d,e=ring(5,5)
    p=a+b*y+c*y**2+d*y**3+e*y**4
    H=(x+3*u+(x+3*u)**4*p)*(x-3*u+(x-3*u)**4*p)
    Q=(exp(s*x)*exp(t*y)*H).coeff(4,4)
    R=(exp(-s*x)*exp(-t*y)*H).coeff(4,4)
    H0=Q*R
    assert H0==-e**2*s**2*u**4+(d**2-c*e)*t**2*s**2*u**4
    print('PASS X+X^4 p(Y) exact single-modulation slice, quartic and cubic parameters killed')
    if tamper:
        assert Q*Q!=H0
        print('REJECT same-sign factor')
def slopes(tamper):
    cases=0
    for e in range(3,10002,2):
        b=e-1
        D=e-2
        floor=[None]+[j*b-6+(j%2) for j in range(1,5)]
        assert floor[3]>3*(D-1) and floor[4]>4*(D-1)
        assert D+floor[3]==floor[4]==4*e-10
        assert e+2-D==4 and 2*e-(2*e-5)==5 and 2*e+2-(2*e-5)==7
        assert 4*e>4*D and 2+5*b>=max(8+D,8+2*D,8+3*D,8+4*D)
        assert 2+4*b+1-8>4*D-2
        for j,lim in ((1,4),(2,2),(3,0),(4,-1)):
            # exceptional layers in the parity-restricted expansion
            start=2+j*b
            top=8+j*D
            for n in range(start+(j%2),top+1,2):
                i=top-n
                if i<=lim:continue
                a=n-start
                # max degree of a product of two amplitude layers with j derivatives
                deg=[0,1,4]+[8]*10
                f=max(deg[1+r]+deg[1+a-r]-j for r in range(a+1))
                assert f<8-i
        cases+=1
    print('PASS',cases,'odd indices e, first through fourth true coefficients')
    if tamper:
        assert 4*(5-2)==2+4*(5-1)+2-8
        print('REJECT bounding the fourth correction by valuation alone; position degree needed')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--tamper',action='store_true');args=ap.parse_args()
    qslice(args.tamper);slopes(args.tamper)
