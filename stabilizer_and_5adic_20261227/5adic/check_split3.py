"""Exact independent finite-field verifier of order-three ideal certificates.
Needs numpy for array operations. All dtypes are integers. No numerical linear solves.
"""
from itertools import combinations_with_replacement,product
from math import factorial,prod
from collections import Counter,defaultdict
from functools import lru_cache
import gzip,json,sys
import numpy as np
if not __debug__:raise RuntimeError('assertions required')
G=list(product(range(5),repeat=2))
O=(0,0)
def times(a,b):
    x,y=a;r,s=b
    return ((x*r-y*s)%5,(y*r+x*s-y*s)%5)
def plus(a,b,sign):
    return ((a[0]+sign*b[0])%5,(a[1]+sign*b[1])%5)
def generate():
    out={}
    p=(1,0)
    for i in range(8):
        q=p
        for j in range(3):
            assert q not in out
            out[q]=(i,j)
            q=times(q,(0,1))
        p=times(p,(1,2))
    out[O]=(8,0)
    assert len(out)==25 and p==(1,0)
    return out
coord=generate()
def groups(n):
    return [[x for x in G if coord[x][0]==i] for i in range(n)]
def norm(x):
    a,b=x
    return (a*a-a*b+b*b)%5
def mon(i,j):
    return tuple(sorted(i+j))
@lru_cache(None)
def monoms(n,t):
    M=list(combinations_with_replacement(range(n),t))
    return M,{a:i for i,a in enumerate(M)}
def normpow(a):
    return (factorial(len(a))//prod(factorial(w) for w in Counter(a).values()))*3**sum(i!=8 for i in a)
def h(n,u,v):
    # y is the independent dual variable; x is the column variable.
    tab=defaultdict(lambda:[0,0])
    for i in G:
        a,b,c,d=[coord[plus(i,r,s)] for r in (u,v) for s in (1,-1)]
        if max(a[0],b[0],c[0],d[0])>=n:continue
        phase=(c[1]+d[1]-a[1]-b[1])%3 if n==8 else 0
        k=mon((a[0],),(b[0],)),mon((c[0],),(d[0],))
        t,w=[(1,0),(0,1),(-1,-1)][phase]
        tab[k][0]+=26*t;tab[k][1]+=26*w
    for a in monoms(n,2)[0]:
        tab[a,a][0]-=(int(u==v)+int(u==plus(O,v,-1)))*normpow(a)
    return [(a,b,t,w) for (a,b),(t,w) in tab.items() if t or w]
def expand(k,p,n,t,theta,rows):
    M,idm=monoms(n,t)
    C=np.zeros((len(M),len(M)),np.int64)
    Q=monoms(n,t-2)[1]
    cache={}
    for u,v,i,j,a,b in rows:
        u,v,i,j=tuple(u),tuple(v),tuple(i),tuple(j)
        assert u in G and v in G and i in Q and j in Q
        assert type(a) is int and type(b) is int and 0<=a<p and 0<=b<p
        if (u,v) not in cache:
            cache[u,v]=h(n,u,v)
        for I,J,r,s in cache[u,v]:
            x=a*r-b*s;y=a*s+b*r-b*s
            val=y if k==1 else x+theta*y
            C[idm[mon(i,I)],idm[mon(j,J)]]+=val
    return (C%p).astype(np.int32)
def average(C,n,t,p):
    # Average the variable permutations by generators. Transposition exchanges x and y.
    M,idx=monoms(n,t)
    def perm(r,f):
        return np.array([idx[tuple(sorted((r+f*j)%8 if j!=8 else 8 for j in a))] for a in M],np.int32)
    # Pullback lookup via all 8 rotations, followed by Frobenius and exchange if n=8.
    Z=C.copy()
    for i in (1,2,4):
        P=perm(i,1)
        Z+=Z[np.ix_(P,P)]
    F=perm(0,5)
    Z+=(Z.T if n==8 else Z)[np.ix_(F,F)]
    if n==9:Z=Z+Z.T
    return Z*pow(32 if n==9 else 16,-1,p)%p
def fourier(p,w):
    B=groups(9)
    def exponent(x,y):
        return (norm(plus(x,y,1))-norm(x)-norm(y))%5
    D=np.zeros((9,9),np.int32)
    for i,j in product(range(9),repeat=2):
        sums={sum(pow(w,exponent(x,y),p) for y in B[j])%p for x in B[i]}
        assert len(sums)==1
        D[i,j]=sums.pop()*pow(5,-1,p)%p
    return D
def symmetric_power(U,t,p):
    # Multiply ordinary polynomial rows one linear form at a time, using last variable.
    T=np.ones((1,1),np.int32)
    for k in range(1,t+1):
        A,idx=monoms(9,k-1)
        M,d=monoms(9,k)
        end=np.array([m[-1] for m in M],np.int32)
        before=np.array([idx[m[:-1]] for m in M],np.int32)
        prev=T[before]
        T=np.zeros((len(M),len(M)),np.int32)
        for j in range(9):
            cols=[d[mon(a,(j,))] for a in A]
            T[:,cols]+=prev*U[end,j,None]
        T%=p
    return T
def project(H,t,p,w):
    Z=fourier(p,w);Y=fourier(p,pow(w,-1,p))
    weights=np.diag(np.array([3]*8+[1],np.int32))
    assert np.array_equal(Y.T@weights@Z%p,weights)
    assert np.array_equal(Y@Z%p,np.eye(9,dtype=np.int32))
    T=symmetric_power(Z,t,p)
    M,idm=monoms(9,t)
    rev=[idm[tuple(sorted((i+4)%8 if i!=8 else 8 for i in a))] for a in M]
    assert np.array_equal(Y,Z[[4,5,6,7,0,1,2,3,8]])
    Yt=T[rev]
    E=np.array([norm(g[0]) for g in groups(9)],np.int32)
    d=E[np.array(M)].sum(axis=1)%5
    assert not np.any(H[d[:,None]!=d])
    B=np.ascontiguousarray(Yt.T);U=np.ascontiguousarray(T.T)
    C=np.empty_like(H);R=np.zeros_like(H)
    assert len(M)*(p-1)**2<2**31
    def dot(x,y):
        return np.einsum('ij,kj->ik',np.ascontiguousarray(x),np.ascontiguousarray(y),dtype=np.int32,optimize=False)%p
    for j in range(5):
        a=np.flatnonzero(d==j)
        C[:,a]=dot(B[:,a],H[np.ix_(a,a)].T)
    for j in range(5):
        a=np.flatnonzero(d==j)
        R[np.ix_(a,a)]=dot(C[a,:],U[a,:])
    return (H+5*R)*pow(6,-1,p)%p
def verify(o,tamper=False):
    p,n,t,w,theta=(o[k] for k in ('p','n','t','w','theta'))
    assert (n,t) in [(9,6),(8,5)] and p in (11,31,41,61)
    assert type(w) is int and 1<w<p and pow(w,5,p)==1
    assert type(theta) is int and 0<=theta<p
    if n==8:
        if theta:assert theta!=1 and pow(theta,3,p)==1
        else:assert p%3==2
    else:assert theta==1
    rows=o['rows']
    assert len(rows)<12000
    M,_=monoms(n,t)
    b=np.array([normpow(m)%p for m in M],np.int32)
    for k in range(2 if theta==0 else 1):
        C=average(expand(k,p,n,t,theta,rows),n,t,p)
        if n==9:C=project(C,t,p,w)
        if not k:C[np.diag_indices(len(M))]-=b
        assert not np.any(C%p)
    print('PASS',p,'n',n,'t',t,'multipliers',len(rows),'all entries',len(M)**2,flush=True)
    if tamper:
        # A single changed multiplier is a separate polynomial. Test its full projection.
        u,v,i,j,a,b0=rows[0]
        delta=[[u,v,i,j,1,0]]
        E=average(expand(0,p,n,t,theta,delta),n,t,p)
        if n==9:E=project(E,t,p,w)
        if not np.any(E) and not theta:
            E=average(expand(1,p,n,t,theta,delta),n,t,p)
        assert np.any(E)
        assert np.any(b%p)
        print('REJECT changed multiplier and doubled target',flush=True)
if __name__=='__main__':
    with gzip.open('split3.json.gz','rt') as f:out=json.load(f)
    assert [(o['p'],o['n']) for o in out]==list(product([11,31,41,61],[8,9]))
    for o in out:
        if not any(s.isdigit() for s in sys.argv[1:]) or str(o['p']) in sys.argv:
            verify(o,'--tamper' in sys.argv)
    print('split-3 certificate check PASS')
