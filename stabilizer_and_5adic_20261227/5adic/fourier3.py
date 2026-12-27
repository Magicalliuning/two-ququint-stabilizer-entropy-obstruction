"""Candidate search with the additional F25 Fourier averaging for the trivial sector."""
from split3 import *
import macsolve
import ctypes as ct
def F9(w,p):
    orb=[[field.times(field.pwr(field.e,i),field.pwr(field.t,j)) for j in range(3)] for i in range(8)]+[[zero]]
    def pair(x,y):
        return (2*x[0]*y[0]-x[0]*y[1]-x[1]*y[0]+2*x[1]*y[1])%5
    return np.array([[pow(5,-1,p)*sum(pow(w,pair(x[0],z),p) for z in y)%p for y in orb] for x in orb],np.int64)
def power(U,t,p):
    n=len(U)
    R=np.ones((1,1),np.int64)
    for j in range(1,t+1):
        m,_,_,_,_=mons(n,j-1)
        nm,d,*_=mons(n,j)
        ix=mons(n,j-1)[1]
        res=np.zeros((len(nm),len(nm)),np.int64)
        targets=np.array([[d[tuple(sorted(x+(k,)))] for x in m] for k in range(n)])
        for i in range(n):
            sel=np.flatnonzero([x[0]==i for x in nm])
            r=R[[ix[nm[g][1:]] for g in sel]]
            z=np.zeros((len(sel),len(nm)),np.int64)
            for k in range(n):
                z[:,targets[k]]+=r*int(U[i,k])
            res[sel]=z%p
        R=res
    return R
def data(t,p):
    w,_=fieldpars(p,9)
    U=F9(w,p)
    _,_,_,_,R=mons(9,t)
    assert np.array_equal(U@U%p,np.eye(9,dtype=int)[mons(9,1)[4][4]])
    Z=power(U,t,p)
    report('symmetric power',Z.shape,'range',Z.min(),Z.max())
    return Z
def images(r0,r1,t):
    R=mons(9,t)[4]
    H=np.stack([R[j] for j,sw in maps(9)])
    U=np.empty((len(r0),32),np.int32);V=np.empty_like(U)
    for i,(j,sw) in enumerate(maps(9)):
        U[:,i]=R[j,r0 if not sw else r1]
        V[:,i]=R[j,r1 if not sw else r0]
    return U,V
def trace(t,p):
    # Trace check for the averaging operator, not used by the final verifier.
    w,_=fieldpars(p,9)
    Z=data(t,p)
    r0,r1,n,raw=pair_orbits(9,t)
    U,V=images(r0,r1,t);neg=mons(9,t)[4][4]
    D=Z[neg[r0,None],U]*Z[r1[:,None],V]
    val=sum(int(k)*int(w) for k,w in zip(D.sum(axis=1),n))%p
    rk=(len(n)+5*val*pow(32,-1,p))*pow(6,-1,p)%p
    report('trace',rk,'vs',len(n))
def modmul(A,B,p):
    # 32-bit integers are safe for the primes <=61 and width <= 3003.
    C=A.astype(np.int32)@B.astype(np.int32) if len(A)<800 else A.astype(np.float64)@B.astype(np.float64)
    return np.rint(C).astype(np.int64)%p
def projected(C,b,Z,t,orb,p):
    r0,r1,n,raw=orb
    neg=mons(9,t)[4][4]
    inv=np.zeros(len(n),np.int64)
    for w in np.unique(n):inv[n==w]=pow(int(w),-1,p)
    m=np.where(raw>=0,(C*inv%p)[raw],0)
    T=modmul(modmul(Z[neg].T,m,p),Z,p)
    out=(C+5*n*T[r0,r1])%p
    return out
def fastcols(Z,orb,sel,p,t):
    R=mons(9,t)[4][4]
    r0,r1,n,raw=orb
    a,b=images(r0[sel],r1[sel],t)
    d=len(r0);s=len(Z);w=len(sel)
    assert s<4000 and max(p,32)<64
    # Local copies for only the distinct input monomial rows.
    left,ia=np.unique(R[r0],return_inverse=True)
    right,ib=np.unique(r1,return_inverse=True)
    report('input rows',len(left),len(right),'output slots',len(sel))
    H=ct.CDLL('./fproject.so')
    H.sums.argtypes=[ct.c_void_p]*5+[ct.c_int]*3
    def ptr(x):return x.ctypes.data
    X=np.ascontiguousarray(ia,dtype=np.int32);Y=np.ascontiguousarray(ib,dtype=np.int32)
    T=np.empty((d,w),np.uint8)
    for lo in range(0,w,512):
        hi=min(w,lo+512)
        B=Z[right].astype(np.uint8)[:,b[lo:hi].ravel()].copy(order='C')
        A=Z[left].astype(np.uint8)[:,a[lo:hi].ravel()].copy(order='C')
        tmp=np.empty((d,hi-lo),np.uint8)
        H.sums(ptr(A),ptr(B),ptr(X),ptr(Y),ptr(tmp),d,hi-lo,p)
        T[:,lo:hi]=tmp
        if not lo or lo%4096==0:report('Fourier panel',lo,hi)
    T[sel,np.arange(w)]=(T[sel,np.arange(w)].astype(np.int32)+32//n[sel])%p
    return T
def candidate(t,p,m=11600,r=16900,seed=9):
    A,b,orb,extra=build(9,t,p)
    Z=data(t,p);rng=np.random.default_rng(seed)
    r0,r1,n,raw=orb
    assert np.all((projected(b,b,Z,t,orb,p)-6*b)%p==0)
    sel=rng.choice(len(n),size=m,replace=False)
    T=fastcols(Z,orb,sel,p,t)
    f=6*b[sel]*(32//n[sel])%p
    def mv(v):
        return np.einsum("i,ij->j",v.astype(np.int32),T,dtype=np.int32,optimize=False)%p
    assert not np.any((mv(b)-f)%p)
    v=rng.integers(0,p,size=len(n))
    assert not np.any((mv(v)-(32//n[sel])*projected(v,b,Z,t,orb,p)[sel])%p)
    report('column audit PASS')
    sub=rng.choice(A.shape[0],size=r,replace=False)
    # Solve the restricted matrix and verify the full projection afterwards.
    H=A[sub].astype(np.float32)
    mat=np.empty((m,r+1),np.float32)
    mat[:,-1]=f
    for lo in range(0,m,256):
        hi=min(m,lo+256)
        z=(H@T[:,lo:hi].astype(np.float32)).astype(np.int32)%p
        mat[lo:hi,:-1]=z.T
    del T
    report('built',mat.shape)
    x=macsolve.solve(mat,p)
    if x is None:return False
    y=np.zeros(A.shape[0],np.int64);y[sub]=x
    g=(A.T@y-b)%p
    loss=projected(g,b,Z,t,orb,p)
    report('full residual',np.count_nonzero(loss))
    if np.any(loss):return False
    np.save('split3_9_%d_%d.npy'%(t,p),y)
    report('positive',p,np.count_nonzero(y))
    return True
if __name__=='__main__':
    if sys.argv[1]=='trace':trace(*map(int,sys.argv[2:]))
    else:candidate(*map(int,sys.argv[1:]))
