"""Construct explicit orbit-sum Macaulay matrices in split characteristic."""
from itertools import product,combinations_with_replacement
from collections import defaultdict,Counter
from math import prod,factorial
from functools import lru_cache
import numpy as np
from scipy import sparse as sp
import sys,time
start=time.time()
def report(*args):print(round(time.time()-start,3),*args,flush=True)
import check3 as field
G=field.G
zero=(0,0)
def N(x):return field.times(x,field.pwr(x,5))[0]
def c(v):return field.coord[v]
def normj(i):return N(field.pwr(field.e,i)) if i<8 else 0
@lru_cache(None)
def mons(n,t):
    m=list(combinations_with_replacement(range(n),t));d={x:i for i,x in enumerate(m)}
    s=np.array([sum(normj(i) for i in x)%5 for x in m],np.int32)
    tags=np.array([factorial(t)//prod(factorial(v) for v in Counter(x).values())*
                3**sum(i<8 for i in x) for x in m],np.int64)
    R=[]
    for b,r in product([0,1],range(8)):
        R.append([d[tuple(sorted((r+(5 if b else 1)*i)%8 if i<8 else 8 for i in x))] for x in m])
    return m,d,s,tags,np.array(R,np.int32)
def maps(n):
    for j in range(16):
        for sw in (range(2) if n==9 else [int(j>=8)]):
            yield j,sw
def pair_orbits(n,t):
    m,d,s,_,R=mons(n,t)
    i,j=np.nonzero(s[:,None]==s);i=i.astype(np.int32);j=j.astype(np.int32)
    g=len(m)
    key=i*g+j
    for r,sw in maps(n):
        u=R[r]
        key=np.minimum(key,(u[j]*g+u[i]) if sw else (u[i]*g+u[j]))
    full=np.full((g,g),-1,np.int32)
    vals,inv,w=np.unique(key,return_inverse=True,return_counts=True)
    full[i,j]=inv
    return vals//g,vals%g,w,full
def htable(n,p,theta):
    # coefficient positions are (bar I, positive J)
    reps=[x for x in G if x<=field.add(zero,x,-1)]
    h={}
    for u,v in product(reps,repeat=2):
        h[u,v]=[(a,b,(t[0]+theta*t[1])%p) for (a,b),t in field.hcoef(n,u,v) if (t[0]+theta*t[1])%p]
    return h
def fieldpars(p,n):
    w=next(i for i in range(2,p) if pow(i,5,p)==1)
    theta=1 if n==9 else next(i for i in range(2,p) if pow(i,3,p)==1)
    return w,theta
def build(n,t,p,theta=None):
    if theta is None:w,theta=fieldpars(p,n)
    else:w=fieldpars(p,9)[0]
    reps0,reps1,wts,rnum=pair_orbits(n,t)
    m,d,E,T,R=mons(n,t)
    mm,dm,S,tags,H=mons(n,t-2)
    target=np.bincount(np.diag(rnum),T,minlength=len(wts)).astype(np.int64)%p
    # Table quotient by simultaneous rotation by tau, already exact in hcoef.
    def encode(u,v):
        i,a=c(u);j,b=c(v)
        return i%4 if i!=8 else 4, j%4 if j!=8 else 4, ((b-a)%3 if max(i,j)!=8 else 0)
    table=htable(n,p,theta);co={};pairs={}
    for (u,v),y in table.items():
        z=encode(u,v)
        assert z not in co or sorted(co[z])==sorted(y)
        co[z]=y;pairs[z]=(u,v)
    cnum={x:j for j,x in enumerate(sorted(co))}
    inv=list(sorted(co))
    Hq=np.array([2*(N(v)-N(u))%5 for u,v in (pairs[z] for z in inv)])
    ng=len(mm);nm=len(m)
    report('pre',n,t,p,'mon',ng,nm,'admissible',wts.sum(),'orbit',len(wts),'equations',len(co))
    L=defaultdict(list)
    for i in range(5):L[i]=[a.astype(np.int32) for a in np.nonzero((S[None,:]-S[:,None]+i)%5==0)]
    cols=[];rows=[];vals=[];ii=[];jj=[];hh=[];nr=0
    for phi,z in enumerate(inv):
        if not co[z] and n==9:continue
        I,J=L[Hq[phi]]
        valid=np.ones(len(I),bool);u,v=pairs[z]
        for r,sw in maps(n):
            def turn(x):
                return field.times(field.pwr(field.e,r%8),field.pwr(x,5 if r>=8 else 1))
            U,V=turn(u),turn(v)
            a=cnum[encode(V,U) if sw else encode(U,V)]
            if a<phi:
                valid[:]=False;break
            if a==phi:
                valid&=I*ng+J<=H[r,J if sw else I]*ng+H[r,I if sw else J]
        I=I[valid];J=J[valid]
        if not len(I):continue
        ii.append(I);jj.append(J);hh.append(np.full(len(I),phi,np.int32))
        row=np.arange(nr,nr+len(I),dtype=np.int32);nr+=len(I)
        cache={}
        def extend(a):
            if a not in cache:
                cache[a]=np.array([d[tuple(sorted(b+a))] for b in mm],np.int32)
            return cache[a]
        for a,b,value in co[z]:
            q=rnum[extend(a)[I],extend(b)[J]]
            assert np.min(q)>=0
            rows.append(row);cols.append(q);vals.append(np.full(len(I),value,np.int32))
    A=sp.coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(nr,len(wts))).tocsr()
    A.data%=p;A.eliminate_zeros()
    report('A',A.shape,A.nnz,'target terms',np.count_nonzero(target),'p,theta,w',p,theta,w)
    return A,target,(reps0,reps1,wts,rnum),(np.concatenate(hh),np.concatenate(ii),np.concatenate(jj),[pairs[z] for z in inv])
if __name__=='__main__':
    n,t,p=map(int,sys.argv[1:4])
    A,b,_,_=build(n,t,p)
    if 'save' in sys.argv:
        np.savez('mac_%d_%d_%d.npz'%(n,t,p),v=A.data,i=A.indices,j=A.indptr,shape=A.shape,b=b)
