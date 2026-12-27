"""Exact F5 Macaulay test over unrestricted extension-field amplitudes.
Construct homogeneous quotients by commutativity and the nine quadratic relations.
The four auxiliary cubic symbols and one quartic symbol are used linearly.
"""
import sys
from itertools import product,combinations
import numpy as np
if not __debug__:raise RuntimeError('assertions required')
V=[(x,y) for x,y in product(range(5),repeat=2) if (x,y)<=(-x%5,-y%5)]
def rep(x,y):return min((x%5,y%5),(-x%5,-y%5))
def sign(s):return np.array([1-2*int(i in s) for i in range(13)],np.int32)
def polys(m):
    return np.array([[x**a*y**(k-a)%5 for x,y in V] for k in range(0,m+1,2) for a in range(k+1)])
def representatives():
    permutations={tuple(V.index(rep(a*x+b*y,c*x+d*y)) for x,y in V)
        for a,b,c,d in product(range(5),repeat=4) if (a*d-b*c)%5}
    assert len(permutations)==240
    seen=set();R=[];count=0
    for n in [5,10]:
        for s in combinations(range(1,13),n):
            if s in seen:continue
            orb={tuple(sorted(g[j] for j in s)) for g in permutations}
            assert seen.isdisjoint(orb)
            seen.update(orb)
            vals=[]
            for t in orb:
                a,b,c=[sum(f(*V[j]) for j in t)%5 for f in (lambda x,y:x*x,lambda x,y:x*y,lambda x,y:y*y)]
                vals.append(bool((a*c-b*b)%5))
            assert len(set(vals))==1
            if vals[0]:
                R.append((s,len(orb)));count+=len(orb)
    assert len(seen)==858 and count==660 and [m for _,m in R]==[120,120,240,120,60]
    return R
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
def derive(s,dim7,tamper=False,extra_y4=False):
    z=polys(4).astype(np.int32);q=polys(2).astype(np.int32);f=sign(s).astype(np.int32)
    assert np.all(((z*np.array([1]+[2]*12))@q.T)%5==0)
    tests=z[:-1] if extra_y4 else z
    if extra_y4:
        y4=np.array([y**4 for x,y in V],np.int32)
        assert all((tests@(y4*np.array([1]+[2]*12)))%5==0)
        assert z[-1]@(y4*np.array([1]+[2]*12))%5!=0
    eq=np.einsum('ik,jk,lk->ijl',tests*f*np.array([1]+[2]*12),z,z).reshape(len(tests),81)%5
    maps=[None,np.eye(9,dtype=np.int32).reshape(9,1,9)]
    dims=[1,9];out('start',s)
    for m in range(2,8):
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
        assert r>0
        e,h=dims[m-4],dims[m-3]
        X=np.einsum('ji,jkl->ikl',z,maps[m-3])%5
        L=X
        for j in range(m-2,m+1):L=L@(np.einsum('ji,jkl->ikl',z,maps[j])%5)%5
        D=(np.eye(e,dtype=np.int32)[None,:,:]*f[:,None,None]*8)
        A=(X[:,:,None,:]*q.T[:,None,:,None]*(-8)).reshape(13,e,4*h)
        mat=np.concatenate((A,D,L),axis=2).reshape(13*e,-1)
        t=echelon(mat);a=echelon(mat[:,:-r])
        out('deg',m,'dim',r,'matrix',mat.shape,'ranks',t,a,'missing',r-(t-a))
        if m==7:
            if extra_y4:
                assert (e,h,r)==(93,163,dim7)
                assert t-a==dim7 and a==745
            else:
                assert (e,h,r)==(84,126,dim7)
                assert t-a==dim7 and a==588
            if tamper:
                # Replace the entire fourth-power block by zero, or omit two rows out of three.
                erased=mat.copy();erased[:,-r:]=0
                assert echelon(erased)==a<t
                short=mat[::3];rank=echelon(short);rank0=echelon(short[:,:-r])
                assert rank-rank0<r
                out('REJECT zero quartic powers and every third row alone',rank,rank0)
            return
        assert t-a<r
if __name__=='__main__':
    for (s,m),d in zip(representatives(),[39,38,36,56,36]):
        out('sign orbit size',m)
        derive(s,d,'--tamper' in sys.argv)
    out('FLOW signs PASS; all 660 rank-16 tables, 5 GL orbits')
