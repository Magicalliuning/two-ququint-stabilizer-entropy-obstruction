"""Generate invariant moments for a Schmidt-rank constraint in 5 x 5.
<worker-node> only. Numerical exploration and integer index construction.
"""
from itertools import product,permutations,combinations_with_replacement
from functools import lru_cache
from collections import Counter,defaultdict
from math import factorial,prod
import numpy as np
import sys,time
start=time.time()
def report(*s):print(round(time.time()-start,3),*s,flush=True)
def arr(x):return np.array(list(x),np.int32)
def code(X):
    return X@np.array([25,5,1],np.int32)
def labels():
    z=arr(product(range(5),repeat=3))
    p=np.column_stack((z,(-z.sum(axis=1))%5))
    J=(np.eye(3,dtype=np.int32)+1)
    q=(p*p).sum(axis=1)%5
    return z,p,J,q
def relations():
    z,p,J,q=labels()
    P=z@J@z.T%5
    # All isometries of the three-dimensional split quadratic space.
    # J has diagonal 2 and off diagonal 1.
    cols=np.where(q==2)[0]
    R=[]
    for i,j,k in product(cols,repeat=3):
        if P[i,j]==P[i,k]==P[j,k]==1:
            r=code(z@z[[i,j,k]]%5)
            R.append(np.arange(125,dtype=np.int32)*125+r)
    assert len(R)==240
    L=set()
    for i in np.where(q==0)[0]:
        if i==0:continue
        L.add(min(code(z[i]*k%5) for k in range(1,5)))
    assert len(L)==6
    # Relation between two quotients l^perp/l via isometries of a line.
    iso={}
    for i in sorted(L):
        h=next(h for h in range(125) if not P[i,h] and q[h]==1)
        iso[i]=code((np.arange(5)[:,None,None]*z[h]+np.arange(5)[None,:,None]*z[i])%5)
    for i,j,k in product(sorted(L),sorted(L),[-1,1]):
        r=iso[i][:,:,None]*125+iso[j][(k*np.arange(5))%5,None,:]
        R.append(r.ravel())
    R=np.sort(np.array(R,dtype=np.int32),axis=1)
    assert R.shape==(312,125)
    assert np.all(q[R//125]==q[R%125])
    return R
def local_table(R):
    z,p,J,q=labels()
    # Pairs (x,y) with equal quadratic sum, modulo simultaneous nonzero scalar.
    X,Y=np.nonzero(q[:,None]==q)
    rnum=np.full(125*125,-1,np.int32)
    raw=np.arange(125*125,dtype=np.int32).reshape(125,125)
    v=np.minimum.reduce([raw[code(z[X]*j%5),code(z[Y]*j%5)] for j in range(1,5)])
    K,d,w=np.unique(v,return_inverse=True,return_counts=True)
    rnum[X*125+Y]=d
    table=np.zeros((len(K),len(R)),np.int32)
    table[rnum[R],np.arange(len(R),dtype=np.int32)[:,None]]=1
    assert np.all(w@table==125)
    return K,rnum,table,w.astype(np.int32)
def permutations_group(R):
    z,p,_,q=labels()
    dic={tuple(x):i for i,x in enumerate(R)}
    def permute(r):
        return arr(dic[tuple(x)] for x in np.sort(r,axis=1))
    L=[];H=[];ch=[]
    for perm in permutations(range(4)):
        v=code(p[:,perm[:3]])
        L.append(permute(v[R//125]*125+R%125))
        H.append(permute((R//125)*125+v[R%125]))
        fix=sum(i==a for i,a in enumerate(perm))
        pairs=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
        fixp=sum(tuple(sorted(perm[i] for i in a)) in (a,b) for a,b in pairs)
        ch.append((1,fix-1,fixp-1))
    tr=permute(R%125*125+R//125)
    return arr(L),arr(H),tr,arr(ch)
def orbit_map(L,H,tr):
    m=len(tr)
    # Simultaneous permutations, exchange of modes and transpose.
    x=np.arange(m*m,dtype=np.int32).reshape((m,m))
    y=np.minimum.reduce([x[np.ix_(g,g)] for g in L])
    y=np.minimum.reduce([y[np.ix_(g,g)] for g in H])
    y=np.minimum(y,y[tr,:][:,tr])
    y=np.minimum(y,y.T)
    o,c=np.unique(y,return_inverse=True)
    return o,c.reshape((m,m)).astype(np.int32)
def projection(L,H,ch,depth=2):
    m=L.shape[1]
    if depth==4:return np.eye(m,dtype=np.int32)
    p=ch@np.array([1,3,2],np.int32)
    if depth==3:
        # exclude only the sign representation
        alt=[(-1)**sum(g[i]>g[j] for i in range(4) for j in range(i+1,4)) for g in permutations(range(4))]
        p=24*np.array([int(i==0) for i in range(24)])-np.array(alt)
    def op(A):
        B=np.zeros((m,m),np.int32)
        for h,w in zip(A,p):
            B[h,np.arange(m)]+=int(w)
        return B
    a,b=op(L),op(H)
    assert np.array_equal(a@b,b@a) and np.array_equal(a@a,24*a)
    return a@b
def all_data(depth=2):
    R=relations()
    K,raw,A,w=local_table(R)
    L,H,tr,ch=permutations_group(R)
    o,cm=orbit_map(L,H,tr)
    D=projection(L,H,ch,depth)
    return R,K,raw,A,w,o,cm,D
def gram(A,w,cm,D):
    # Frobenius Gram of projected orbit sums divided by 25, no denominator.
    # Coefficients are D/576 on one factor (D=I for depth=4).
    k=cm.max()+1
    G=A.T.astype(np.int64)@(w[:,None]*A)
    S=G@D
    scale=1 if np.max(D)==1 else 576
    assert np.array_equal(S.T,S) and np.array_equal(S@D,scale*S)
    # integer matmul using float checked by entrywise integral bounds
    r=G.shape[0]
    A1=np.zeros((k,r*r),np.float64)
    A1[cm.ravel(),np.arange(r*r)]=1
    B=(S.astype(float)@A1.reshape(k,r,r)@G.astype(float)).reshape(k,-1)
    values=np.asarray([np.bincount(cm.ravel(),b,minlength=k) for b in B])
    bound=int(abs(S).max())*int(G.max())*r**2*int(np.bincount(cm.ravel()).max())
    assert bound<2**53 and np.all(values==np.round(values))
    return values.astype(np.int64)
if __name__=='__main__':
    from scipy.linalg import qr
    R,K,raw,A,w,o,cm,D=all_data()
    report('relations',R.shape,'pairs',len(K),'multiplicities',Counter(A.sum(axis=1)),'orbits',len(o))
    report('rank local',np.linalg.matrix_rank(A.astype(float)),'D range',np.min(D),np.max(D))
    for n in (2,3,4):
        _,_,_,_,_,_,_,D=all_data(n)
        G=gram(A,w,cm,D)
        assert np.array_equal(G,G.T)
        v=np.linalg.eigvalsh(G)
        report(n,'G',G.shape,'rank',sum(v>1e-4),'range',np.min(v),np.max(v),'gap',np.min(v[v>1e-4]))
