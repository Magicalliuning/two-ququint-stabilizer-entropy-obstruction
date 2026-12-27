if not __debug__: raise RuntimeError('run without -O')
"""F5 checks for ADIC_MAIN.md. No floating point or random samples."""
import argparse
from itertools import product,combinations
from collections import Counter
from math import factorial,prod
import numpy as np
from flint import nmod_mat
from check_adic5 import ring,poly

def ranks(tamper):
    # Exact leading monomial bound in 4 variables.
    for a in product(range(5),repeat=4):
        if sum(a)>=8: assert prod(i+1 for i in a)>=25
        if sum(a)==6:
            assert all(sum(1 for v in product(*(range(i+1) for i in a)) if sum(v)==k)>=m
                       for k,m in enumerate([1,2,3,3,3,2,1]))
    # All nonzero subset sizes have a unique centered set once two moments are known.
    poss={}
    for r in range(1,5):
        for s in combinations(range(5),r):
            if sum(s)%5:continue
            key=(r,sum(i*i for i in s)%5)
            assert key not in poss;poss[key]=s
    assert len(poss)==6
    print('PASS 625 leading exponent vectors, centered subsets',poss)
    U=list(product(range(5),repeat=2));E=[min((x,y),(-x%5,-y%5)) for x,y in U]
    R=sorted(set(E));coords=[R.index(u) for u in E]
    W=nmod_mat([[pow(x,i,5)*pow(y,j,5) for i,j in U] for x,y in U],5)
    Vin=np.array(W.inv().tolist(),dtype=int)
    index=np.array([[5*((a+x)%5)+(b+y)%5 for a,b in U] for x,y in U])
    counts=Counter()
    for m in range(4096):
        signs=[1]+[1-2*((m>>i)&1) for i in range(12)]
        f=np.array([signs[k] for k in coords],int)
        co=Vin@f%5
        d=max(sum(u) for x,u in zip(co,U) if x)
        r=nmod_mat(f[index].tolist(),5).rank()
        counts[d,r]+=1
        a,b,c=[sum(int(f[k])*x**i*y**j for k,(x,y) in enumerate(U))*
               pow(factorial(i)*factorial(j),-1,5)%5 for i,j in [(2,0),(1,1),(0,2)]]
        if d==6:
            assert (a,b,c)==(3*co[14]%5,co[18]%5,3*co[22]%5)
            assert r==(16 if (4*a*c-b*b)%5 else 15)
    assert counts=={(0,1):1,(4,5):18,(6,15):180,(6,16):660,(8,25):3237}
    print('PASS all even binary signs f(0)=1 by (degree,translation rank)',sorted(counts.items()))
    if tamper:
        assert sum(m for (d,r),m in counts.items() if d==6)!=counts[6,16]
        assert set([sum(i*i for i in s)%5 for s in ((1,4),(2,3))])=={2,3}
        print('REJECT merging the rank-15 and rank-16 types, omitting second line moment')

def covariance(tamper):
    # Work in the 25-dimensional truncated polynomial representation.
    U=list(product(range(5),repeat=2));rows={u:i for i,u in enumerate(U)}
    def matrix(j,derivative):
        a=np.zeros((25,25),int)
        for k,w in enumerate(U):
            v=list(w);v[j]+=(-1 if derivative else 1)
            if tuple(v) in rows:a[rows[tuple(v)],k]=w[j] if derivative else 1
        return a
    X=[matrix(j,False) for j in range(2)]
    D=[matrix(j,True) for j in range(2)]
    I=np.eye(25,dtype=int)
    def ex(A):
        b=I.copy();c=I.copy()
        for k in range(1,5):
            c=(c@A)%5;b=(b+pow(factorial(k),-1,5)*c)%5
        return b
    G=np.array([[pow(2,sum(v),5) if tuple(x+y for x,y in zip(v,w))==(4,4) else 0
                for w in U] for v in U],int)
    total=0
    for ops in (X,D):
        for a,b,c in product(range(5),repeat=3):
            H=(a*ops[0]@ops[0]+b*ops[0]@ops[1]+c*ops[1]@ops[1])%5
            R=ex(H);S=ex(-H)
            assert not ((R.T@G@R-G)%5).any()
            assert not ((R@S-I)%5).any()
            for T in X+D:
                assert not ((S@T@R-T-T@H+H@T)%5).any()
            total+=1
    print('PASS',total,'quadratic shears, pairing and 1000 conjugations')
    if tamper:
        H=X[0]@X[0];T=D[0]
        assert ((ex(-H)@T@ex(H)-T+T@H-H@T)%5).any()
        print('REJECT wrong commutator sign')
    # mod 5 identity coefficient of powers of the truncated logarithm
    # and of its inverse. [0](g-1)^i=(-1)^i for 0<=i<=4.
    (z,)=ring(1)
    L=sum(((-1)**(j+1)*pow(j,-1,5)*z**j for j in range(1,5)),poly(0))
    def ev(A):
        return sum((-1)**j*A.at(j) for j in range(5))%5
    assert [ev(L**j) for j in range(5)]==[1,0,0,0,1]
    print('PASS half-weight trace mod delta^4, [0] log(g)^j',[ev(L**j) for j in range(5)])
    x,y,l,m=ring(2,2);P=(1+l*x)*(1+m*y)
    assert (P.diff(0)**2*P**4).coeff(4,1)==l**6*m
    assert (P.diff(1)**2*P**4).coeff(1,4)==m**6*l
    print('PASS small-height separated X^4Y,XY^4 coefficients with unrestricted units')
    if tamper:
        assert (P.diff(0)**2*P**3).coeff(4,1)!=l**6*m
        print('REJECT wrong reciprocal power')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--tamper',action='store_true')
    args=ap.parse_args()
    ranks(args.tamper);covariance(args.tamper)
