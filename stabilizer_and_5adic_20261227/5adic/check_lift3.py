"""Characteristic-zero rank certificate for the paired flat ideal.
Use on <worker-node> only. Requires check_split3.py (monomials, h), numpy, scipy,
python-flint, plus fproject.so for n=9. No numerical algebra or search code.
"""
from check_split3 import (G,O,coord,mon,monoms,norm,normpow,plus,h)
from collections import defaultdict
from itertools import product,combinations
from functools import lru_cache
from math import isqrt
from fractions import Fraction
import sys,time,json,gzip,ctypes
import numpy as np
from scipy.sparse import csr_matrix
from flint import nmod_mat
if not __debug__:raise RuntimeError('assertions required')
start=time.monotonic()
def report(*x):print(round(time.monotonic()-start,2),*x,flush=True)
def root(p,k):
    assert all(p%j for j in range(2,isqrt(p)+1))
    return next(x for x in range(2,p) if pow(x,k,p)==1)
def powers(n,t,p):
    w=root(p,5);theta=root(p,3) if n==8 else 1
    pts=[next(x for x in G if coord[x]==(j,0)) for j in range(n)]
    def entry(a,b,s):
        terms=0
        for x in G:
            j,l=coord[x]
            if j==b:
                r=norm(plus(pts[a],x,1))-norm(pts[a])-norm(x)
                terms+=pow(w,r*s,p)*pow(theta,l*s,p)
        return terms*pow(5,-1,p)%p
    X,Y=[np.array([[entry(i,j,s) for j in range(n)] for i in range(n)],np.int64) for s in (1,-1)]
    D=np.diag([3 if i<8 else 1 for i in range(n)])
    P=[(j+4)%8 if j!=8 else 8 for j in range(n)]
    assert np.array_equal(Y.T@D@X%p,D)
    assert np.array_equal(X@X%p,np.eye(n,dtype=np.int64)[P])
    def expand(U):
        v=np.ones((1,1),np.int64)
        for s in range(1,t+1):
            A,idx=monoms(n,s-1);B,d=monoms(n,s)
            x=np.array([i[-1] for i in B],np.int32)
            prev=v[[idx[i[:-1]] for i in B]]
            v=np.zeros((len(B),len(B)),np.int64)
            for j in range(n):
                cols=[d[mon(a,(j,))] for a in A]
                v[:,cols]+=U[x,j,None]*prev
            v%=p
        return v
    assert n*p*p<2**63
    Z=expand(X)
    if n==8:return Z,expand(Y)
    assert np.array_equal(Y,X[P])
    M,d=monoms(n,t)
    return Z,Z[[d[tuple(sorted(P[j] for j in a))] for a in M]]
class Orbits:
    def __init__(self,n,t):
        self.n=n;self.t=t
        self.M,self.d=M,d=monoms(n,t)
        self.sz=m=len(M)
        self.H=[]
        for r,b in product(range(8),(1,5)):
            perm=np.array([d[tuple(sorted((r+b*j)%8 if j!=8 else 8 for j in a))] for a in M],np.int32)
            for swap in ((0,1) if n==9 else (int(b==5),)):
                self.H.append((perm,swap))
        self.g=len(self.H)
        q=[norm(next(x for x in G if coord[x]==(j,0))) for j in range(n)]
        E=np.array([sum(q[j] for j in a)%5 for a in M])
        i,j=(a.astype(np.int32) for a in np.nonzero(E[:,None]==E))
        canonical=i*m+j
        for a,b in self.images(i,j):canonical=np.minimum(canonical,a*m+b)
        keys,idmap,self.w=np.unique(canonical,return_inverse=True,return_counts=True)
        assert np.all(self.g%self.w==0)
        self.i,self.j=keys//m,keys%m
        self.index=np.full((m,m),-1,np.int32)
        self.index[i,j]=idmap
        self.D=len(keys)
    def images(self,i,j):
        for r,sw in self.H:
            yield (r[j],r[i]) if sw else (r[i],r[j])
    def parse(self,cols):
        s=[]
        for i,j in cols:
            assert type(i) is int and type(j) is int and min(i,j)>=0 and max(i,j)<self.sz
            k=self.index[i,j]
            assert k>=0 and (self.i[k],self.j[k])==(i,j)
            s.append(k)
        assert len(s)==len(set(s))
        return np.array(s,np.int32)
    def trace(self,p=62011):
        X,Y=powers(self.n,self.t,p)
        assert self.D<p
        z=0
        for a,b in self.images(self.i,self.j):
            assert self.D*self.g*p*p<2**63
            z+=int((self.w*Y[self.i,a]*X[self.j,b]).sum())
        return (self.D+5*z*pow(self.g,-1,p))*pow(6,-1,p)%p
@lru_cache(None)
def factors(a):
    r=set()
    for i,j in combinations(range(len(a)),2):
        r.add(((a[i],a[j]),a[:i]+a[i+1:j]+a[j+1:]))
    return sorted(r)
def rational_rank(rows):
    # Sparse rational elimination. Reuse the normalized pivot rows exactly.
    piv={}
    for row in rows:
        v={k:Fraction(q) for k,q in enumerate(row) if q}
        while v:
            k=min(v);a=v[k]
            if k not in piv:
                piv[k]={j:x/a for j,x in v.items()}
                break
            for j,x in piv[k].items():
                v[j]=v.get(j,0)-a*x
                if not v[j]:del v[j]
    return len(piv)
@lru_cache(None)
def equations(n):
    return {(u,v):h(n,u,v) for u,v in product(G,repeat=2)}
def restriction(o,C):
    # Enumerate every generator intersecting C by factoring each output monomial.
    tab=defaultdict(list)
    for (u,v),hq in equations(o.n).items():
        for a,b,r,s in hq:tab[a,b].append((u,v,r,s))
    rows=defaultdict(lambda:[0]*(2*len(C)))
    for j,c in enumerate(C):
        assert o.i[c]!=o.j[c] # N^t vanishes in these coordinates
        orb=set(o.images(o.i[c],o.j[c]))
        assert len(orb)==o.w[c]
        for i1,i2 in orb:
            for a,I in factors(o.M[i1]):
                for b,J in factors(o.M[i2]):
                    for u,v,r,s in tab[a,b]:
                        v0=rows[u,v,I,J]
                        v0[j]+=r;v0[j+len(C)]+=s
    cleaned={tuple(row) for row in rows.values() if any(row)}
    if o.n==8:
        assert not cleaned
        return 0
    assert all(not any(row[len(C):]) for row in cleaned)
    report('distinct nonzero restriction rows',len(cleaned))
    return rational_rank(cleaned)
def generators(o,p,rows):
    theta=root(p,3) if o.n==8 else 1
    Q=equations(o.n);I=monoms(o.n,o.t-2)[1]
    vals=[];cols=[];ptr=[0]
    for u,v,i,j in rows:
        u,v,i,j=map(tuple,(u,v,i,j))
        assert u in G and v in G and i in I and j in I
        row=defaultdict(int)
        for a,b,r,s in Q[u,v]:
            k=o.index[o.d[mon(i,a)],o.d[mon(j,b)]]
            if k>=0:row[k]+=r+theta*s
        for k,w in row.items():
            if w%p:vals.append(w%p);cols.append(k)
        ptr.append(len(cols))
    assert max(np.diff(ptr))*p*p<2**31
    return csr_matrix((vals,cols,ptr),shape=(len(rows),o.D),dtype=np.int32)
def project(o,p,X,Y,rows,cols):
    # Direct small-block implementation of (6*|H|/w_j) times each column of Pi.
    i,j=o.i[rows],o.j[rows]
    T=np.zeros((len(rows),len(cols)),np.int64)
    for a,b in o.images(o.i[cols],o.j[cols]):
        T+=Y[np.ix_(i,a)]*X[np.ix_(j,b)]
    return (5*T+(rows[:,None]==cols)*(o.g//o.w[cols]))%p
def dense_columns(o,p,X,Y,C):
    if o.n==8:
        return np.vstack([project(o,p,X,Y,np.arange(i,min(i+512,o.D)),C).astype(np.uint8)
                           for i in range(0,o.D,512)])
    assert o.g==32 and p==11
    sums=ctypes.CDLL('./fproject.so').sums
    sums.restype=None;sums.argtypes=[ctypes.c_void_p]*5+[ctypes.c_int]*3
    a,b=(np.array(v,np.int32).T.copy() for v in zip(*o.images(o.i[C],o.j[C])))
    ia,ra=np.unique(o.i,return_inverse=True);ib,rb=np.unique(o.j,return_inverse=True)
    ra=np.ascontiguousarray(ra,np.int32);rb=np.ascontiguousarray(rb,np.int32)
    T=np.empty((o.D,len(C)),np.uint8)
    for start in range(0,len(C),384):
        out=T[:,start:start+384]
        sl=slice(start,start+out.shape[1])
        A=np.ascontiguousarray(Y[np.ix_(ia,a[sl].ravel())],np.uint8)
        B=np.ascontiguousarray(X[np.ix_(ib,b[sl].ravel())],np.uint8)
        tmp=np.empty(out.shape,np.uint8)
        assert max(A.size,B.size,tmp.size)<2**31
        sums(A.ctypes.data,B.ctypes.data,ra.ctypes.data,rb.ctypes.data,tmp.ctypes.data,o.D,len(a[sl]),p)
        out[:]=tmp
    T[C,np.arange(len(C))]=(T[C,np.arange(len(C))]+o.g//o.w[C])%p
    # Cross-check a selection of complete rows including the identity summand.
    idx=np.unique(np.r_[np.arange(0,o.D,1543),C[::251]])
    assert np.array_equal(T[idx],project(o,p,X,Y,idx,C))
    return T
def exact_det(A,p,panels,tamper):
    n=len(A)
    assert A.shape==(n,n) and sum(panels)==n and all(type(b) is int and 0<b<=384 for b in panels)
    assert 384*p*p<2**31
    def dot(x,y):
        return np.einsum('ij,kj->ik',np.ascontiguousarray(x),np.ascontiguousarray(y),
                         dtype=np.int32,optimize=False)%p
    d=1;k=0
    if tamper:
        b=panels[0]
        Z=A[:b,:b].copy();Z[:,0]=Z[:,1]
        assert not nmod_mat(Z.tolist(),p).det()
        report('REJECT repeated first minor column')
    for b in panels:
        j=k+b
        Z=nmod_mat(A[k:j,k:j].tolist(),p)
        rem=int(Z.det())
        assert rem!=0,(k,b)
        d=d*rem%p
        if j<n:
            U=np.array(Z.inv().tolist(),dtype=np.int32)
            assert np.array_equal(dot(U,A[k:j,k:j].T),np.eye(b,dtype=np.int32))
            right=np.ascontiguousarray(dot(U,A[k:j,j:].T).T)
            for lo in range(j,n,512):
                W=A[lo:lo+512,j:]
                W-=dot(A[lo:lo+512,k:j],right)
                W%=p
        k=j
        if j==n or k%1536==0:report('eliminated',j,'running determinant',d)
    return d
def verify(n,tamper=False,upper=False):
    with gzip.open('lift3_%d.json.gz'%n,'rt') as f:pack=json.load(f)
    t,p=pack['t'],pack['p']
    assert pack['n']==n and (n,t,p) in ((8,5,31),(9,6,11))
    o=Orbits(n,t)
    trace=o.trace()
    C=o.parse(pack['cols']);J=o.parse(pack['pivcols'])
    report('sector',n,'orbits',o.D,'rank Pi',trace,'C',len(C))
    r=restriction(o,C)
    X,Y=powers(n,t,p)
    T=project(o,p,X,Y,C,C)
    det0=int(nmod_mat(T.tolist(),p).det())
    assert det0!=0
    assert trace-len(C)+r==len(J)==len(pack['rows'])
    assert (o.D,trace,len(C),r,len(J))=={8:(7940,1434,5,0,1429),9:(58739,10008,74,31,9965)}[n]
    report('restriction rank',r,'coordinate determinant mod',p,det0,'exact upper bound',len(J))
    if tamper:
        K=C.copy();K[0]=K[1]
        assert not nmod_mat(project(o,p,X,Y,K,K).tolist(),p).det()
        assert trace-len(C)+(r+1)!=len(J)
        report('REJECT duplicated restricted coordinate and changed dimension')
    if upper:return
    A=generators(o,p,pack['rows'])
    report('sparse generators',A.shape,A.nnz)
    D=dense_columns(o,p,X,Y,J)
    report('projected columns',D.shape)
    H=np.empty((len(J),len(J)),np.int32)
    for lo in range(0,len(J),256):
        H[lo:lo+256]=(A@D[:,lo:lo+256].astype(np.int32)).T%p
    del D
    report('built matrix',H.shape)
    det=exact_det(H,p,pack['panels'],tamper)
    assert det!=0
    report('PASS sector',n,'selected determinant mod',p,det,'lower = upper',len(J))
if __name__=='__main__':
    for n in (8,9):
        if not any(k.isdigit() for k in sys.argv[1:]) or str(n) in sys.argv:
            verify(n,'--tamper' in sys.argv,'--upper' in sys.argv)

