"""Low memory panel elimination to discover *candidate* modular relations.
A positive answer is always rechecked separately with exact integers.
"""
import numpy as np,ctypes as ct
from split3 import build,report
import sys
lib=ct.CDLL('./macpanel.so')
lib.pivots.argtypes=[ct.c_void_p]*4+[ct.c_int]*4
lib.submod.argtypes=[ct.c_void_p]*2+[ct.c_int]*4
def solve(X,p,B=384,chunk=768,record=None):
    assert X.flags.c_contiguous and X.dtype==np.float32
    m,n=X.shape;n-=1;r=0;U=[]
    origin=np.arange(m)
    assert B*p*p<2**23
    for k in range(0,n,B):
        if r==m:break
        l=min(n-k,B)
        pos=np.empty(l,np.int32)
        per=np.empty(m-r,np.int32)
        inv=np.empty(l*l,np.float32)
        rank=lib.pivots(X[r:,k:].ctypes.data,per.ctypes.data,pos.ctypes.data,inv.ctypes.data,m-r,l,n+1,p)
        if rank==0:continue
        inv=inv[:rank**2].reshape(rank,rank)
        pos=pos[:rank]+k
        take=per[:rank]+r
        if record is not None:record.append((origin[take].copy(),pos.copy()))
        # Move old non-pivot rows among the first rank to vacated positions.
        x=X[take,k:].copy()
        extra=take[take>=r+rank]
        if len(extra):
            X[extra,k:]=X[per[rank:][per[rank:]<rank]+r,k:]
            origin[extra]=origin[per[rank:][per[rank:]<rank]+r]
        T=(inv@x).astype(np.int32)%p
        assert np.array_equal(T[:,pos-k],np.eye(rank,dtype=np.int32))
        X[r:r+rank,k:]=T
        U.append((r,pos))
        V=X[r:r+rank,k:]
        for i in range(r+rank,m,chunk):
            A=X[i:i+chunk,k:]
            M=np.ascontiguousarray(A[:,pos-k])
            Z=M@V
            lib.submod(A.ctypes.data,Z.ctypes.data,len(A),A.shape[1],n+1,p)
        r+=rank
        if k==0 or k%(4*B)==0 or rank<l:
            report('panel',k,'rank',rank,'total',r,'remaining',m-r)
    bad=np.any(X[r:,-1])
    report('rank',r,'vs',m,n,'consistent',not bad)
    if bad:return None
    u=np.zeros(n,np.int64)
    for i,pos in reversed(U):
        rows=X[i:i+len(pos)]
        base=pos.min()
        u[pos]=(rows[:,-1].astype(np.int64)-rows[:,base:-1].astype(np.int64)@u[base:])%p
    return u
def candidate(n,t,p):
    A,b,_,_=build(n,t,p)
    X=np.empty((A.shape[1],A.shape[0]+1),np.float32)
    X[:,:-1]=A.T.toarray()
    X[:,-1]=b
    c=solve(X,p)
    if c is not None:
        assert not np.any((A.T@c-b)%p)
        np.save('split3_%d_%d_%d.npy'%(n,t,p),c)
        report('rechecked positive',np.count_nonzero(c))
if __name__=='__main__':candidate(*map(int,sys.argv[1:4]))
