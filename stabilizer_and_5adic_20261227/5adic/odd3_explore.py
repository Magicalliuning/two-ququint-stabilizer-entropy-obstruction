from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from check_adic5 import ring,poly,Poly
from check_odd3 import exp
import sympy as S
from time import monotonic
def choices(e):
    D=defaultdict(list)
    for i in range(5):
        for j in range(5):
            d=i+j
            for k in range(1,(e*(d-1)+1)//2):
                D[F(k,d-1)].append((i,j,(-1)**(k+d-1),k))
    return D
def compute(e,r,pr=False,nobase=False):
    C=choices(e)[r]
    x,y,s,t,u,v,*a=ring(6,len(C))
    def f(X,Y,d):return X+sum((w*X**i*Y**j*(ep if d else 1) for (i,j,ep,k),w in zip(C,a)),poly(0))
    Q=(exp(s*x)*exp(t*y)*f(x+3*u,y+3*v,0)*f(x-3*u,y-3*v,1)).coeff(4,4)
    N=Poly({i:(-1)**sum(i[:6])*m%5 for i,m in Q.items()})
    an=S.symbols('a:'+str(len(a)))
    rel=defaultdict(lambda:0);flags=[]
    for i,m in Q.items():
        w=sum(i[2:4])*r+sum(i[4:6])*(e-r)-6*r
        if w<0 or w==0 and sum(i[4:6])>0:
            rel[i[:6]]+=int(m)*S.prod(z**p for z,p in zip(an,i[6:]))
    n1=len(rel)
    for i,m in (Q*N).items():
        rel[(1,)+i[:6]]+=int(m)*S.prod(z**p for z,p in zip(an,i[6:]))
    if not rel:
        print(e,r,'no relations',C,flush=True);return
    if nobase: print(r,'total',len(rel),'signs',n1);return
    G=S.groebner(list(rel.values()),*an,order='grlex',modulus=5)
    left=[]
    for z in an:
        if all(G.reduce(z**i)[1] for i in range(1,10)):left.append(int(str(z)[1:]))
    print(e,r,'total',len(rel),'signs',n1,'d',len(G),'remain',[(i,C[i]) for i in left],flush=True)
    if pr and left: print(G,flush=True)
if __name__=='__main__':
    import sys
    e=int(sys.argv[1]);rs=list(map(F,sys.argv[2:])) if len(sys.argv)>2 else sorted(choices(e),reverse=True)
    for r in rs:compute(e,r,True)
