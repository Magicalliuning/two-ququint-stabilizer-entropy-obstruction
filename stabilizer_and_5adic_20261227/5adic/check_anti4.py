"""Exact polynomial verifier for antiunitary order four with local parity square.
Integer sparse position expansion, integer Gram products, Fraction norm bound.
"""
from collections import Counter,defaultdict
from itertools import combinations_with_replacement,product
from math import factorial,prod
from flint import fmpz_mat
from fractions import Fraction
import gzip,json,sys,time
if not __debug__:raise RuntimeError('assertions required')
P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]
D=2**42
V=list(product(range(5),repeat=2))
def conjugate(i):return 5*(i//5)+(-i)%5
def basis(x,j,dual):
    y=(-j if dual else j)%5
    if x%5==0:return [(P[y],2,0)]
    s=(1 if x%5 in (1,4) else -1)*(-1 if dual else 1)
    return [(P[y+5],1,0),(P[y+10],0,s)]
def merge(X,Y):
    out=defaultdict(lambda:[0,0])
    for r,a,b in X:
        for s,c,d in Y:
            z=out[r*s]
            z[0]+=a*c-b*d;z[1]+=b*c+a*d
    return [(k,u,v) for k,(u,v) in out.items() if u or v]
def raw():
    # B and its coefficient-conjugate are scaled by four; C by 16.
    def pair(u,dual):
        h,k=u
        return [merge(basis(x+h,y+k,dual),basis(x-h,y-k,dual)) for x,y in V]
    W=[u for u in V if u<=tuple(-i%5 for i in u)]
    B={u:pair(u,False) for u in W};Y={u:pair(u,True) for u in W}
    H={}
    for u,v in product(W,repeat=2):
        tab=defaultdict(lambda:[0,0])
        for i,j in zip(Y[u],B[v]):
            for k,a,b in merge(i,j):tab[k][0]+=a;tab[k][1]+=b
        H[u,v]=[(k,a,b) for k,(a,b) in tab.items() if a or b]
    r=Counter();im=Counter()
    for u,v in product(W,repeat=2):
        a=(1+int(any(u)))*(1+int(any(v)))
        for k,b,c in merge(H[u,v],H[v,u]):
            r[k]+=a*b;im[k]+=a*c
    assert not any(im.values())
    N=[(P[i]*P[conjugate(i)],1,0) for i in range(15)]
    R=merge([(i,x,0) for i,x in r.items() if x],N)
    T=N
    for _ in range(4):T=merge(T,N)
    return Counter({i:v for i,v,j in R}),Counter({i:v for i,v,j in T})
def orbit(code):
    u=[];m=1
    for i,p in enumerate(P):
        c=0
        while code%p==0:code//=p;c+=1
        if c:u+=c*[i];m*=factorial(c)
    assert code==1 and len(u)==10
    assert sum(i>=10 for i in u)%2==0 and sum(i%5 for i in u)%5==0
    return {prod(P[5*(j//5)+(j*b)%5] for j in u) for b in range(1,5)},factorial(10)//m
def accum(q,M,R):
    parity,h=q
    rows=[m for m in combinations_with_replacement(range(15),5) if
          sum(x>=10 for x in m)%2==parity and sum(m)%5==h]
    a=[prod(P[i] for i in m) for m in rows]
    b=[prod(P[conjugate(i)] for i in m) for m in rows]
    assert len(rows)==len(M) and len(M[0])>0 and all(len(r)==len(M[0]) and all(type(v) is int for v in r) for r in M)
    n=len(a);Z=fmpz_mat(M).transpose()
    print('block',q,'monomials',n,'factors',len(M[0]),flush=True)
    count=4 if h else 1
    for i in range(0,n,160):
        G=fmpz_mat(M[i:i+160])*Z
        for j,row in enumerate(G.tolist()):
            x=a[i+j]
            for y,v in zip(b,row):R[x*y]+=int(v)*count
def verify(L,loss,tamper):
    with gzip.open('anti4_%d.json.gz'%L,'rt') as f:o=json.load(f)
    assert (o['n'],o['t'],o['D'],o['L'])==(15,5,D,L)
    assert [tuple(q) for q,M in o['blocks']]==list(product((0,1),repeat=2))
    C,N=raw()
    G=Counter()
    for q,M in o['blocks']:accum(q,M,G)
    keys=C.keys()|N.keys()|G.keys()
    bins=Counter();scale=10**6*D**2;num=0;count=0
    while keys:
        orb,m=orbit(next(iter(keys)));keys.difference_update(orb)
        num+=1;count+=len(orb)
        assert len({(C[x],N[x]) for x in orb})==1
        r=sum(C[x]*(scale//256)-N[x]*L*D**2-G[x]*10**6 for x in orb)
        b=sum(N[x] for x in orb)*D**2
        d=len(orb)*m
        bins[0,d]+=r*r
        bins[1,d]+=(r-1000*b)**2
        bins[2,d]+=(r-(scale if P[0]**10 in orb else 0))**2
    def err(k):return sum(Fraction(v,scale**2*d) for (j,d),v in bins.items() if j==k)
    print('orbits',num,'covered',count,'exact squared residual',err(0))
    assert err(0)<Fraction(loss,10**6)**2 and L-loss>=78400
    if tamper:
        assert err(1)>Fraction(loss,10**6)**2 and err(2)>Fraction(loss,10**6)**2
        print('REJECT target +1/1000 and extra monomial square')
    print('PASS strict P >',Fraction(L-loss,10**6),flush=True)
if __name__=='__main__':
    a=[int(v) for v in sys.argv[1:] if v.isdigit()]
    verify(*(a or [78800,1]),'--tamper' in sys.argv)

