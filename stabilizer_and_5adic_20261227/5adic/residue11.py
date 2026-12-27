"""Finite sign tests for partial/full involutions in characteristic 11."""
from itertools import product
from flint import nmod_mat
import numpy as np
import sys
p=11;w=3;t=5
def one(verbose=True):
    D=[]
    for a,b in product(range(5),repeat=2):
        U=np.zeros((5,5),np.int64)
        for j in range(5):U[(j+a)%5,j]=pow(w,b*(j+3*a),11)
        D.append(U)
    D=np.array(D)
    X=list(product(range(5),repeat=2));neg=np.array([X.index((-a%5,-b%5)) for a,b in X])
    P=[i for i,j in enumerate(neg) if i<j]
    V=np.array(list(product([t,-t],repeat=len(P))),np.int64)
    S=np.ones((len(V),25),np.int64)
    S[:,P]=S[:,neg[P]]=V
    R=np.eye(5,dtype=np.int64)[[0,4,3,2,1]]
    L=(np.einsum('ia,ajk->ijk',S,D)*pow(5,-1,11))%11
    assert not np.any((np.einsum('ijk,akj->ia',L,D)-S)%11)
    for sign in (1,-1):
        j=np.flatnonzero(np.all((L@R-sign*L)%11==0,axis=(1,2)))
        if verbose:print('sign',sign,'valid masks',len(j),j.tolist())
        if sign==1:
            mask=set(map(int,j))
            if not (len(j)==15 and np.all((V[j]<0).sum(axis=1)==8)): raise ValueError('unexpected valid mask count or negative-entry count')
            pos=V[j];restricted=L[j]
        else:assert not len(j)
    # The passive reduced matrix has the same characteristic polynomial whenever a pure pair exists.
    pol=nmod_mat(restricted[0].tolist(),11).charpoly()
    assert list(map(int,pol.coeffs()))==[0,0,9,2,10,1]
    keep=set()
    for i,Z in enumerate(L):
        A=nmod_mat(Z.tolist(),11)
        if A.charpoly()==pol and A.rank()==3:keep.add(i)
    assert mask==keep
    if verbose:print('rank 3 and matching characteristic polynomial',pol,'same set',len(keep))
    if '--tamper' in sys.argv:
        shifted=L.copy();shifted[:,1,1]=(shifted[:,1,1]+1)%11
        assert not np.any(np.all((shifted@R-shifted)%11==0,axis=(1,2)) &
                          np.all((L@R-L)%11==0,axis=(1,2)))
        assert np.any((np.einsum('ijk,akj->ia',L,D)-2*S)%11)
        print('REJECT changed reduced entry and doubled readings')
    return pos,restricted,D,P
if __name__=='__main__':one()
