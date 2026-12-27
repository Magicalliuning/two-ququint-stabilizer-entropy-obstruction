"""Arithmetic of the averaged Fourier projection on the two order-three sectors."""
from split3 import *
from fourier3 import power
def fourier(n,p,theta=None,w=None):
    omega,t=fieldpars(p,n)
    if w is None:w=omega
    if theta is None:theta=t
    a=[field.pwr(field.e,i) for i in range(8)]+[zero]
    def pair(x,y):
        return (N(field.add(x,y,1))-N(x)-N(y))%5
    def entry(i,j,sign):
        return sum(pow(w,sign*pair(a[i],field.times(a[j],field.pwr(field.t,l))),p)*pow(theta,sign*l,p)
                   for l in (range(3) if j<8 else [0]))*pow(5,-1,p)%p
    X,Y=[np.array([[entry(i,j,s) for j in range(n)] for i in range(n)],np.int64)
                        for s in (1,-1)]
    D=np.diag([3 if v<8 else 1 for v in range(n)])
    assert np.array_equal(Y.T@D@X%p,D)
    R=mons(n,1)[4][4]
    assert np.array_equal(X@X%p,np.eye(n,dtype=int)[R])
    return X,Y
def powers(n,t,p):
    a,b=fourier(n,p)
    X=power(a,t,p)
    Y=power(b,t,p) if n==8 else X[mons(9,t)[4][4]]
    return X,Y
def images(n,t,r0,r1):
    R=mons(n,t)[4]
    U,V=[],[]
    for j,sw in maps(n):
        U.append(R[j,r1 if sw else r0]);V.append(R[j,r0 if sw else r1])
    return np.array(U,np.int32).T.copy(),np.array(V,np.int32).T.copy()
def dimension(n,t,p=62011):
    X,Y=powers(n,t,p)
    r0,r1,w,_=pair_orbits(n,t)
    U,V=images(n,t,r0,r1)
    vals=(Y[r0[:,None],U]*X[r1[:,None],V]).sum(axis=1)
    order=U.shape[1]
    q=int((vals*w).sum())*pow(order,-1,p)%p
    dim=(len(w)+5*q)*pow(6,-1,p)%p
    report('trace',n,t,p,'ambient',len(w),'image',dim)
    return dim
def ordinary(n,t,p,orb,sel,rows=None):
    X,Y=powers(n,t,p)
    i,j,w,_=orb
    if rows is None:rows=np.arange(len(i))
    L,R=images(n,t,i[sel],j[sel])
    size=L.shape[1]
    result=np.zeros((len(rows),len(sel)),np.int32)
    for k in range(size):
        result+=(Y[np.ix_(i[rows],L[:,k])]*X[np.ix_(j[rows],R[:,k])]).astype(np.int32)
    result*=5
    result+=(rows[:,None]==sel)*(size//w[sel]).astype(np.int32)
    return result%p
if __name__=='__main__':
    import flint
    for n,t,p in [(8,5,31),(9,6,11)]:
        d=dimension(n,t)
        A,b,orb,_=build(n,t,p)
        zeros=np.where(np.diff(A.tocsc().indptr)==0)[0]
        P=ordinary(n,t,p,orb,zeros,zeros)
        report('zero restriction',P.shape,flint.nmod_mat(P.tolist(),p).rank())
