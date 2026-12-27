"""Select invertible submatrices. No part of this selector is needed for verification."""
from project3 import *
from fourier3 import fastcols
from macsolve import solve
import json,gzip
def narrow(A,bound):
    c=np.flatnonzero(np.diff(A.tocsc().indptr)<=bound)
    while True:
        Z=A[:,c]
        s=np.where(np.diff(Z.indptr)==1)[0]
        if not len(s):return c
        c=np.delete(c,np.unique(Z.indices[Z.indptr[s]]))
def build_cert(n,t,p,m,r,seed):
    A,b,orb,extra=build(n,t,p)
    r0,r1,w,_=orb
    cols=narrow(A,0 if n==8 else 9)
    assert not np.any(b[cols])
    rng=np.random.default_rng(seed)
    sel=rng.choice(A.shape[1],m,replace=False)
    sub=rng.choice(A.shape[0],r,replace=False)
    if n==8:T=ordinary(n,t,p,orb,sel)
    else:T=fastcols(powers(n,t,p)[0],orb,sel,p,t)
    H=A[sub].astype(np.int32)
    X=np.zeros((m,r+1),np.float32)
    for lo in range(0,m,256):
        hi=min(m,lo+256)
        X[lo:hi,:-1]=((H@T[:,lo:hi].astype(np.int32))%p).T
    record=[]
    solve(X,p,record=record)
    isel=sel[np.concatenate([v for v,j in record])]
    jsel=sub[np.concatenate([j for v,j in record])]
    h,i,j,pairs=extra
    M=mons(n,t-2)[0]
    def coords(z):return np.stack([r0[z],r1[z]],axis=1).tolist()
    o=dict(n=n,t=t,p=p,cols=coords(cols),pivcols=coords(isel),panels=[len(v) for v,j in record],
           rows=[[pairs[h[q]][0],pairs[h[q]][1],M[i[q]],M[j[q]]] for q in jsel])
    with gzip.GzipFile('lift3_%d.json.gz'%n,'wb',compresslevel=7,mtime=0) as f:
        f.write(json.dumps(o,separators=(',',':')).encode())
    report('saved',n,len(cols),len(isel),o['panels'])
if __name__=='__main__':
    if sys.argv[1]=='9':build_cert(9,6,11,11200,16300,8)
    else:build_cert(8,5,31,1650,2500,3)
