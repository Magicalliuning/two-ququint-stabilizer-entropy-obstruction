from macsolve import *
import scipy.sparse as sp
def extension(p):
    n,t=8,5
    A,b,_,_=build(n,t,p,0)
    D,e,_,_=build(n,t,p,1)
    assert np.array_equal(b,e) and A.shape==D.shape
    B=D-A
    H=sp.bmat([[A.T,-B.T],[B.T,(A-B).T]],format='csr')
    H.data%=p
    H.eliminate_zeros()
    d=np.concatenate((b,np.zeros_like(b)))
    X=np.empty((H.shape[0],H.shape[1]+1),np.float32)
    X.fill(0)
    v=H.tocoo()
    X[v.row,v.col]=v.data
    X[:,-1]=d
    report('extension',p,X.shape)
    x=solve(X,p)
    assert x is not None and not np.any((H@x-d)%p)
    np.save('split3_8_5_%d.npy'%p,x.reshape(2,-1))
    report('extension positive',p)
if __name__=='__main__':extension(int(sys.argv[1]))
