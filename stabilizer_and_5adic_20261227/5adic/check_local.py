"""Hessian and local stability of the two cubic orbits. Exact Z[2cos(2pi/5)]."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
import sys
V=list(product(range(5),repeat=2))
R=[(x,y) for x,y in V if (x,y)<=(-x%5,-y%5)]
def verify(ok,label):
    if not ok:raise ValueError(label)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def scale(s,x):return s*x[0],s*x[1]
def mul(x,y):
    a,b=x;c,d=y
    return a*c+b*d,a*d+b*c-b*d
def nonnegative(x):
    # twice (a + b sigma) = 2a-b + b sqrt(5)
    a,b=x;t=2*a-b
    if t>=0:return b>=0 or t*t>=5*b*b
    return b>0 and 5*b*b>=t*t
def h(k,u):
    j=(k[0]*u[0]+k[1]*u[1])%5
    return [(2,0),(0,1),(-1,-1),(-1,-1),(0,1)][j]
def freq(u,d):
    x,y=u
    return ((6*x*x+2*y*y)%5,(4*x*y+6*d*y*y)%5)
def block(d,k,fault):
    col={u:freq(u,d) for u in R}
    verify(len(set(col.values()))==13,'relative frequencies')
    A=B=C=(-4,0)
    for u,v in product(R,repeat=2):
        if tuple((a-b)%5 for a,b in zip(col[u],col[v]))!=k:continue
        m=2*(1+int(any(u)))*(1+int(any(v)))
        if fault==2:m//=2
        s,t=h(k,v),h(k,u)
        A=add(A,scale(m,mul(s,s)))
        B=add(B,scale(m,mul(s,t)))
        C=add(C,scale(m,mul(t,t)))
    return A,B,C
def certify(fault=0):
    allblocks=[]
    for d in (0,1):
        shape=Counter()
        for k in R[1:]:
            A,B,C=block(d,k,fault)
            shape[A,B,C]+=1
            a,c=[add(r,(-56-int(fault==1),0)) for r in (A,C)]
            det=add(mul(a,c),scale(-1,mul(B,B)))
            verify(nonnegative(a) and nonnegative(c) and nonnegative(det),'Hessian lower bound')
            allblocks.append(det)
        if not fault:print('d =',d,'blocks',dict(shape))
    verify(len(allblocks)==24 and (0,0) in allblocks,'sharp tangent curvature')
    r=F(1,15) if fault!=3 else F(1,14)
    # 2*sqrt(2/25) < 566/1000, 2sqrt2 < 283/100
    verify(F(566,1000)**2>F(8,25) and F(283,100)**2>8,'root upper bounds')
    verify(F(24,25)<F(98,100)**2 and 4+4*F(49,625)-F(8,25)<=4,'centered Gram norms')
    err=(2+F(566,1000)+F(283,100)*r+r*r)*r
    verify(err**2<F(56,625),'positive difference')
    gap=(F(8,25)-err)**2-F(2,25)*(1+r*r)**2*(F(2,5)+F(98,100)*r)**2
    verify(gap>F(1,1250)*(1+r*r)**4,'local radius and remainder')
    if not fault:print('radius',r,'unnormalized excess/r^2 >=',gap,'normalized > 1/1250')
if __name__=='__main__':
    certify()
    if '--tamper' in sys.argv:
        for i in (1,2,3):
            try:certify(i)
            except ValueError as e:print('REJECT',e)
            else:raise RuntimeError('tamper accepted')
    print('LOCAL PASS')

