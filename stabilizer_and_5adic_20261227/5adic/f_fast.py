from f_sign import *
from time import monotonic
from flint import nmod_mat
start=monotonic()
def out(*x):print('%.2f'%(monotonic()-start),*x,flush=True)
def echelon(A,proj=False):
    r,c=A.shape
    R,t=nmod_mat((A%5).tolist(),5).rref()
    if not proj:return t
    U=np.array([[int(r) for r in row] for row in R.tolist()[:t]],np.int32)
    pivots=np.argmax(U!=0,axis=1)
    assert np.array_equal(U[:,pivots],np.eye(t))
    free=np.setdiff1d(np.arange(c),pivots)
    ans=np.zeros((c,len(free)),np.int32)
    ans[free]=np.eye(c-t,dtype=np.int32)
    ans[pivots]=(-U[:,free])%5
    return ans
def derive(s,nmax=9):
    z=polys(4).astype(np.int32);q=polys(2).astype(np.int32);f=sign(s).astype(np.int32)
    eq=np.einsum('ik,jk,lk->ijl',z*f*np.array([1]+[2]*12),z,z).reshape(9,81)%5
    maps=[None,np.eye(9,dtype=np.int32).reshape(9,1,9)]
    dims=[1,9];out('start',s)
    for m in range(2,nmax+1):
        d=dims[-1];p=dims[-2]
        a=np.zeros((36,p,9,d),np.int8)
        T=maps[-1]
        for i,(j,k) in enumerate(combinations(range(9),2)):
            a[i,:,j,:]=T[k];a[i,:,k,:]=-T[j]
        a=a.reshape(-1,9*d)
        if m==2:a=np.vstack([a,eq])
        U=echelon(a,True);r=U.shape[1]
        maps.append(U.reshape(9,d,r));dims.append(r)
        if m<4:continue
        if not r:return m
        e,h=dims[m-4],dims[m-3]
        X=np.einsum('ji,jkl->ikl',z,maps[m-3])%5
        L=X
        for j in range(m-2,m+1):L=L@(np.einsum('ji,jkl->ikl',z,maps[j])%5)%5
        D=(np.eye(e,dtype=np.int32)[None,:,:]*f[:,None,None]*8)
        A=(X[:,:,None,:]*q.T[:,None,:,None]*(-8)).reshape(13,e,4*h)
        mat=np.concatenate((A,D,L),axis=2).reshape(13*e,-1)
        t=echelon(mat);a=echelon(mat[:,:-r])
        out('deg',m,'dim',r,'matrix',mat.shape,'ranks',t,a,'missing',r-(t-a))
        if t-a==r:return m
if __name__=='__main__':
    import sys
    for i,(s,D,l) in enumerate(cases()):
        if len(sys.argv)>1 and str(i) not in sys.argv[1:]:continue
        out('end',s,derive(s))

