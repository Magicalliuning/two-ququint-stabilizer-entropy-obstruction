"""720 cubic rays, Gram bounds via 105 decimal place complex-ball LDL.
Coordinates u/25 at the nine representatives are *unweighted*.
"""
from itertools import product
from functools import lru_cache
import sys, time
from flint import arb,acb,ctx
from check3 import G,times,pwr,e,O,add,t
if not __debug__:raise RuntimeError('assertions required')
start=time.monotonic()
def log(*a):print('%.2f'%(time.monotonic()-start),*a,flush=True)
def norm(x):return times(x,pwr(x,5))[0]
def bil(x,y):return (norm(add(x,y,1))-norm(x)-norm(y))%5
def tr(x):return (2*x[0]-x[1])%5
def phase(a,x):return tr(times(a,pwr(x,3)))
X=[pwr(e,i) for i in range(8)]+[O]
w=[3]*8+[1];q=[norm(x) for x in X]
def count(powers):
    c=[0]*5
    for h in powers:c[h%5]+=1
    return tuple(c[i]-c[4] for i in range(4))
one=(1,0,0,0)
def bar(x):
    a,b,c,d=x
    return a-b,-b,d-b,c-b
def mul(x,y):
    a,b,c,d=x;u,v,r,s=y
    h=b*s+c*r+d*v
    return a*u+c*s+d*r-h,a*v+b*u+d*s-h,a*r+b*v+c*u-h,a*s+b*r+c*v+d*u-h
def scalar_sum(seq):
    return tuple(sum(t) for t in zip(*seq))
def times_int(z,k):return tuple(k*i for i in z)
@lru_cache(None)
def reps():
    U=[]
    for a in G:
        if a==O:continue
        # Non-degenerate first difference of the homogeneous cubic Tr(a x^3)
        # has polar 6*Tr(a u x y), test all 24 nonzero directions.
        for u in G:
            if u==O:continue
            def d(z):return (phase(a,add(z,u,1))-phase(a,z))%5
            z1,z2=(1,0),(0,1)
            def pol(x,y):return (d(add(x,y,1))-d(x)-d(y)+d(O))%5
            assert (pol(z1,z1)*pol(z2,z2)-pol(z1,z2)**2)%5
        U.append([times_int(count([phase(a,x)]),5) for x in X])
        for k in range(5):
            U.append([count([phase(a,z)+k*norm(z)+bil(x,z) for z in G]) for x in X])
    assert len(U)==144
    for row in U:
        assert scalar_sum(times_int(mul(x,bar(x)),j) for x,j in zip(row,w))==(625,0,0,0)
    return U
def ldl(A,factor,shift):
    n=len(A)
    # Every pivot is real by Hermitian symmetry. Use only the strict lower side.
    L=[];diagonal=[]
    for i in range(n):
        u=[];v=[]
        for j in range(i):
            value=factor*A[i][j]
            for k in range(j):value-=v[k]*L[j][k].conjugate()
            v.append(value)
            u.append(value/diagonal[j])
        d=(factor*A[i][i]).real+shift
        for j in range(i):d-=(v[j]*u[j].conjugate()).real
        if not d>0:return False
        L.append(u);diagonal.append(d)
    return True
def bound(tamper=False):
    ctx.dps=105
    base=(acb(0,2)*arb.pi()/5).exp()
    root=[base**i for i in range(5)]
    def cv(z):return sum(a*r for a,r in zip(z,root))
    U=[[cv(z)/25 for z in row] for row in reps()]
    log('cubic and normalization checks',len(U)*5,'rays')
    Q=[[[] for _ in range(144)] for _ in range(5)]
    for i,r in enumerate(U):
        for p in range(5):Q[p][i]=[None]*(i+1)
        conjugate=[z.conjugate()*b for z,b in zip(r,w)]
        for j in range(i+1):
            v=[a*b for a,b in zip(conjugate,U[j])]
            G0=[]
            for s in range(5):
                h=sum(x*root[s*m%5] for x,m in zip(v,q))
                G0.append(h*h*h*h.conjugate())
            for p in range(5):Q[p][i][j]=sum(u*root[-s*p%5] for s,u in enumerate(G0))
    for p,M in enumerate(Q):
        assert ldl(M,1,-arb(1)/10)
        assert ldl(M,-1,arb(7))
        log('PASS charge',p,'Gram(3,1) between 1/10 and 7, order 144')
    if tamper:
        assert not ldl(Q[0],1,-arb(2))
        A=[row[:] for row in Q[1]];A[0][0]=acb(0)
        assert not ldl(A,1,-arb(1)/10)
        log('REJECT lower eigenvalue 2 and erased diagonal')
if __name__=='__main__':bound('--tamper' in sys.argv)

