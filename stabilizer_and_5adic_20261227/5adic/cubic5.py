"""Exact F5 checks of the affine order-five equality case."""
from itertools import product
from fractions import Fraction as Q
from collections import Counter
import sys
V=list(product(range(5),repeat=2))
W=V[1:]
C=list(product(range(5),repeat=4))
GL=[(a,b,c,d) for a,b,c,d in C if (a*d-b*c)%5]
def val(F,x,y):
    a,b,c,d=F
    return (a*x**3+b*x*x*y+c*x*y*y+d*y**3)%5
def signature(F):
    return tuple(val(F,x,y) for x,y in V)
def det(F,u,v):
    a,b,c,d=F
    return ((3*a*u+b*v)*(c*u+3*d*v)-(b*u+c*v)**2)%5
def good(F):
    return all(det(F,u,v) for u,v in W)
def orbit(F):
    return {tuple(val(F,a*x+b*y,c*x+d*y) for x,y in V) for a,b,c,d in GL}
def check(ok,label):
    if not ok:
        raise ValueError(label)
def gauss(F):
    """Return the 625 squared moduli as integer multiples of 1/625,
    verified in Z[w] by cyclotomic coefficient comparisons."""
    out=Counter()
    for u,v in V:
        for p,q in V:
            t=[0]*5
            for x,y in V:
                r=(val(F,x,y)-val(F,x+u,y+v)+p*(x+3*u)+q*(y+3*v))%5
                t[r]+=1
            h=[sum(w*t[(i+j)%5] for i,w in enumerate(t)) for j in range(5)]
            check(h[1:]==[h[1]]*4,'integer norm')
            out[h[0]-h[1]]+=1
    return out
def main(fault=0):
    check(len(GL)==480,'GL2')
    allF={signature(F) for F in C if good(F)}
    f=(1,0,1,0);g=(1,0,1,1 if fault!=1 else 2)
    A,B=orbit(f),orbit(g)
    check(not A&B and A|B==allF and (len(A),len(B))==(80,160),'two cubic orbits')
    for F,S in [(f,A),(g,B)]:
        h=gauss(F)
        check(h==Counter({625:1,0:24,25:600}),'Weyl values')
        pure=sum(Q(i,625)**2*k for i,k in h.items())/25
        check(pure==Q(49+int(fault==2),625),'purity')
        if not fault:print('cubic',F,'GL orbit',len(S),'stabilizer',480//len(S),'Weyl',dict(h),'purity',pure)
    # Canonical cubic F=a*x^3/3+b*x^2*y+c*x*y^2 (plus a row phase).
    n=0
    for a,b,c in product(range(5),repeat=3):
        if not (a*c-b*b)%5:continue
        if a and b:continue
        n+=1
        for d in range(1,5):
            slopes=set()
            exceptions=[]
            for u in range(5):
                x=(a*u+b*d)%5;y=(b*u+c*d)%5;z=c*u%5
                if x:
                    slopes.add((z-y*y*pow(x,-1,5))%5)
                else:
                    exceptions.append(u)
                    check(y!=0,'linear coefficient')
            check(len(slopes)>=2+3*int(fault==3),'two different quadratic masks')
            check(len(exceptions)==int(bool(a)),'exception count')
    check(n==36,'normal forms')
    # Direct sums in all determinant and translation formulas.
    for a in range(1,5):
        for c in range(5):
            for x,y in V:
                u,v=x,y
                s=0
                for _ in range(5):
                    s+=a*u*u
                    u,v=(u+v)%5,(v+c)%5
                check((u,v,s%5)==(x,y,a*c*c%5),'fifth power phase')
            if c:
                r=a*a*pow(c,-1,5)%5
                m=r*r*pow(a,-1,5)%5
                check(m*a%5==r*r%5 and r*m*m*c%5==1,'affine conjugation')
    check(Q(1,13)+(Q(9,16)-Q(4,26))**2/100>Q(49,625),'projector expectation')
    check((1+Q(24**2,624-100))/25>Q(49,625),'fixed subspace')
    check(4*Q(4,5)*Q(45,4)>16,'quadratic discriminant')
    if not fault:print('normal-form masks',4*n,'fifth-power phases, affine conjugations and scalar bounds PASS')
if __name__=='__main__':
    main()
    if '--tamper' in sys.argv:
        for i in [1,2,3]:
            try:main(i)
            except ValueError as e:print('REJECT',e)
            else:raise RuntimeError('tamper accepted')
