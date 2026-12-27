"""Symmetry-adapted ideal/SOS search for the fixed-point-free order-three sectors.
Exploration only; saved candidates must pass the separate certificate verifier.
"""
from itertools import combinations_with_replacement,product
from functools import lru_cache
from math import factorial,prod
import numpy as np
from scipy import linalg as la, sparse as sp, optimize as opt
import time,sys,os
np.set_printoptions(precision=5,suppress=True)
start=time.time()
def report(*a):print('%7.2f'%(time.time()-start),*a,flush=True)
def mul(x,y):
    a,b=x;c,d=y
    return ((a*c-b*d)%5,(a*d+b*c-b*d)%5)
def pw(x,j):
    y=(1,0)
    for _ in range(j):y=mul(y,x)
    return y
G=list(product(range(5),repeat=2))
Z=(0,0);T=(0,1)
g8=next(x for x in G if pw(x,4)==(4,0))
coords={mul(pw(g8,j),pw(T,k)):(j,k) for j,k in product(range(8),range(3))}
assert len(coords)==24
coords[Z]=(8,0)
def add(x,y,t=1):return ((x[0]+t*y[0])%5,(x[1]+t*y[1])%5)
def norm(x):return mul(x,pw(x,5))[0]
NORM=np.array([norm(pw(g8,j)) for j in range(8)]+[0],np.int32)
def f(j):return j*5%8 if j!=8 else 8
def r(j):return (j+1)%8 if j!=8 else 8
@lru_cache(None)
def mons(n,t):
    mo=list(combinations_with_replacement(range(n),t))
    dic={x:i for i,x in enumerate(mo)}
    def sortedind(a):return dic[tuple(sorted(a))]
    F=np.array([sortedind(map(f,m)) for m in mo],np.int32)
    R=np.array([sortedind(map(r,m)) for m in mo],np.int32)
    E=np.array([sum(NORM[i] for i in m)%5 for m in mo],np.int32)
    M=np.array([factorial(t)//prod(factorial(m.count(x)) for x in set(m)) for m in mo],np.float64)
    return mo,dic,F,R,E,M
@lru_cache(None)
def combine(n,a,b):
    A=mons(n,a)[0];B=mons(n,b)[0];d=mons(n,a+b)[1]
    return np.array([[d[tuple(sorted(i+j))] for j in B] for i in A],np.int32)
def orbits(I,J,F,R,cmplx,H=None,HF=None,HR=None):
    """Representatives for the real part and signed imaginary part."""
    if H is None:H=np.zeros_like(I);HF=HR=np.zeros(1,np.int32)
    n=len(F);h=len(HF);swp=np.arange(h,dtype=np.int32) if h==1 else hs.swap
    def code(i,j,k):return ((k.astype('int64')*n+i)*n+j)
    x=code(I,J,H);y=x.copy()
    for _ in range(8):
        y=np.minimum(y,code(I,J,H))
        I=R[I];J=R[J];H=HR[H]
    # Frobenius is conjugate-linear in non-real sector.
    ii,jj,hh=F[I],F[J],HF[H]
    for _ in range(8):
        y=np.minimum(y,code(jj,ii,swp[hh]) if cmplx else code(ii,jj,hh))
        ii=R[ii];jj=R[jj];hh=HR[hh]
    return x,y
class Orbit:
    def __init__(self,n,t):
        self.n=n;self.t=t;self.c=n==8
        self.m,_,F,R,E,self.M=mons(n,t);d=len(E)
        i,j=np.nonzero(E[:,None]==E);i=i.astype(np.int32);j=j.astype(np.int32)
        self.i=i;self.j=j
        self.id=np.full((d,d),-1,np.int32);self.id[i,j]=np.arange(len(i),dtype=np.int32)
        x,y=orbits(i,j,F,R,self.c)
        adj=y[self.id[j,i]]
        self.canonical=np.minimum(y,adj)
        self.rep,self.ri,count=np.unique(self.canonical,return_inverse=True,return_counts=True)
        self.nr=len(count)
        self.ri=self.ri.astype(np.int32)
        self.sz=count.astype(np.int32)
        self.w=1/np.sqrt(count[self.ri])
        self.sign=np.sign(adj-y).astype(np.int8) if self.c else np.zeros_like(i,dtype=np.int8)
        ii=self.sign!=0
        self.ii=np.zeros_like(i)
        if np.any(ii):
            un,inverse=np.unique(self.ri[ii],return_inverse=True)
            self.ii[ii]=self.nr+inverse
            self.d=self.nr+len(un)
        else:self.d=self.nr
        self.I=np.bincount(self.ri,self.w*(i==j),minlength=self.d)
        assert np.isclose(self.I@self.I,len(self.m))
    def contract(self,arr):
        y=np.bincount(self.ri,arr.real*self.w,minlength=self.d)
        if self.c:y+=np.bincount(self.ii,arr.imag*self.w*self.sign,minlength=self.d)
        return y
    def expand(self,v):
        return self.w*(v[self.ri]+1j*self.sign*v[self.ii]) if self.c else self.w*v[self.ri]
    def random(self):
        z=np.random.randn(self.n)+1j*np.random.randn(self.n);z/=la.norm(z)
        mon=np.array([np.prod(z[list(m)]) for m in self.m])*np.sqrt(self.M)
        return self.contract(mon[self.i]*mon[self.j].conj()),z
class Hsystem:
    def __init__(self):
        def label(z):
            j,k=coords[z]
            return (j%4 if j!=8 else 4,k)
        def point(s):return Z if s[0]==4 else mul(pw(g8,s[0]),pw(T,s[1]))
        def canonical(u,v):
            p,a=label(u);q,b=label(v)
            return (p,q,(b-a)%3 if p<4 and q<4 else 0)
        self.h=sorted({canonical(u,v) for u in G for v in G})
        self.h=[(point((p,0)),point((q,k))) for p,q,k in self.h]
        dic={canonical(a,b):i for i,(a,b) in enumerate(self.h)}
        def permute(g):return np.array([dic[canonical(*g(a,b))] for a,b in self.h],np.int32)
        self.F=permute(lambda a,b:(pw(a,5),pw(b,5)))
        self.R=permute(lambda a,b:(mul(a,g8),mul(b,g8)))
        self.swap=permute(lambda a,b:(b,a))
        self.E=np.array([2*(norm(a)-norm(b))%5 for a,b in self.h],np.int32)
    def equations(self,n):
        m,dic,_,_,_,M=mons(n,2)
        w=np.exp(2j*np.pi/3) if n==8 else 1.
        for u,v in self.h:
            a={}
            def entry(x,p):
                j,k=coords[add(x,p)];l,b=coords[add(x,p,-1)]
                if j>=n or l>=n:return 0,0
                scale=np.sqrt((1 if j==8 else 3)*(1 if l==8 else 3))
                return dic[tuple(sorted((j,l)))],w**((k+b)%3)/scale
            for x in G:
                i,b=entry(x,u);j,c=entry(x,v)
                if b and c:a[i,j]=a.get((i,j),0)+26*np.conj(b)*c
            if u==v:
                for i,q in enumerate(M):a[i,i]=a.get((i,i),0)-(1+(u==Z))*q
            yield [(i,j,z) for (i,j),z in a.items() if abs(z)>1e-12]
hs=Hsystem()
def ideal(o):
    n,t=o.n,o.t
    _,_,F,R,E,M=mons(n,t-2)
    h,i,j=np.nonzero((hs.E[:,None,None]+E[None,:,None]-E)%5==0)
    h,i,j=h.astype(np.int32),i.astype(np.int32),j.astype(np.int32)
    x,y=orbits(i,j,F,R,o.c,h,hs.F,hs.R)
    _,a=orbits(j,i,F,R,o.c,hs.swap[h],hs.F,hs.R)
    mask=x==np.minimum(y,a)
    H,I,J=h[mask],i[mask],j[mask]
    D=combine(n,t-2,2)
    ri=[];ci=[];data=[]
    s=2 if o.c else 1
    for h,q in enumerate(hs.equations(n)):
        sel=np.flatnonzero(H==h)
        U=I[sel];V=J[sel]
        if len(sel)==0:continue
        for i,j,c in q:
            l=D[U,i];r=D[V,j];idx=o.id[l,r]
            assert np.all(idx>=0)
            w=o.w[idx]*np.sqrt((M[U]*M[V])/(o.M[l]*o.M[r]))
            def addterm(a,b,d):
                ri.append(a);ci.append(b);data.append(d)
            addterm(o.ri[idx],s*sel,w*c.real)
            if o.c:
                z=w*o.sign[idx]
                addterm(o.ii[idx],s*sel,z*c.imag)
                addterm(o.ri[idx],s*sel+1,-w*c.imag)
                addterm(o.ii[idx],s*sel+1,z*c.real)
    A=sp.coo_matrix((np.concatenate(data),(np.concatenate(ri),np.concatenate(ci))),shape=(o.d,s*len(H))).tocsc()
    A.data[abs(A.data)<1e-13]=0.;A.eliminate_zeros()
    return A,(H,I,J)
class Mixed:
    def __init__(self,o,b,q):
        a=o.t-b;n=o.n;self.o=o;self.b=b;self.q=q
        *_,ea,ma=mons(n,a);*_,eb,mb=mons(n,b)
        i,j=np.nonzero((ea[:,None]-eb)%5==q);self.i=i;self.j=j
        T=combine(n,a,b)
        K=T[i[:,None],j[None,:]]
        Y=o.id[K,K.T]
        assert np.all(Y>=0)
        self.d=len(i)
        m=ma[i]*mb[j]
        self.id=Y.ravel()
        self.w=np.sqrt((m[:,None]*m[None,:])/(o.M[K]*o.M[K.T])).ravel()
        self.mult=1 if q==0 else 4
    def forward(self,full):
        return (self.w*full[self.id]).reshape(self.d,self.d)
    def back(self,A):
        f=self.w*A.ravel()*self.mult
        if self.o.c:
            x=np.bincount(self.id,f.real,minlength=len(self.o.i))+1j*np.bincount(self.id,f.imag,minlength=len(self.o.i))
        else:x=np.bincount(self.id,f.real,minlength=len(self.o.i))
        return x
    def cone(self,full):
        M=self.forward(full)
        v,U=la.eigh(M,driver="evd",overwrite_a=True,check_finite=False)
        r=np.count_nonzero(v<0)
        self.last=v
        self.neg=U[:,:r]*np.sqrt(-v[:r])
        return np.sum(v[:r]**2)*self.mult,self.back(-self.neg@self.neg.T.conj())
def check(o,A,pairs,B):
    y,z=o.random();n=o.n
    vals=np.array([0 if j>=n else z[j]*(np.exp(2j*np.pi*k/3) if o.c else 1)/np.sqrt(1 if j==8 else 3) for j,k in map(coords.get,G)])
    d=dict(zip(G,vals))
    mat=np.array([[d[add(x,u)]*d[add(x,u,-1)] for x in G] for u in G])
    H,I,J=pairs
    _,_,_,_,_,M=mons(n,o.t-2)
    mon=np.array([np.prod(z[list(m)]) for m in mons(n,o.t-2)[0]])*np.sqrt(M)
    def vals_h(v):
        a,b=hs.h[v];return (np.vdot(mat[G.index(a)],mat[G.index(b)])*26-(a==b)*(1+(a==Z)))
    ht=np.array([vals_h(h) for h in range(len(hs.h))])
    h=ht[H]*mon[I].conj()*mon[J]
    f=o.expand(y)
    for Q in B:
        M=Q.forward(f)
        assert la.norm(M-M.T.conj())<1e-10
        assert la.eigvalsh(M,subset_by_index=[0,0])[0]>-1e-9
    for b in sorted(set(Q.b for Q in B)):
        g=sum(Q.back(Q.forward(f)) for Q in B if Q.b==b)
        assert la.norm(o.contract(g)-y)<1e-9
    # Parity and average projection. Check the P-1/13 vector from h^2.
    print('checks pass. n=',n,' projected norm',la.norm(y),'trace',o.I@y,'hval',la.norm(h))
def prepare(n,t,bvals=None,check_data=False):
    o=Orbit(n,t);report('Orbit n,t',n,t,'raw',len(o.i),'real',o.d,'I2',o.I@o.I)
    A,pairs=ideal(o);report('ideal',A.shape,A.nnz)
    if bvals is None:bvals=range(t//2+1)
    B=[Mixed(o,b,q) for b in bvals for q in [0,1]]
    report('blocks',[(Q.b,Q.q,Q.d) for Q in B])
    if check_data:check(o,A,pairs,B)
    return o,A,pairs,B
def optimize(n,t,bvals=None,steps=200):
    o,A,pairs,B=prepare(n,t,bvals,True)
    if max(A.shape)>6500:return
    Q,R,p=la.qr(A.toarray(),mode='full',pivoting=True)
    d=np.diag(R)
    rank=int(np.count_nonzero(abs(d)>1e-9));W=Q[:,rank:].copy()
    report('rank',rank,'null',W.shape,'rank tail',d[max(0,rank-2):rank+2],'traceProj',la.norm(W.T@o.I))
    if W.shape[1]==0:return
    L=W.T@o.I;z0=L/(L@L)
    cnt=0
    def cost(x):
        nonlocal cnt
        cnt+=1
        x=x+z0*(1-x@L)
        y=W@x
        full=o.expand(y)
        g=0.;val=0.
        for b in B:
            v,h=b.cone(full);g=g+h;val+=v
        grad=W.T@o.contract(g)
        gproj=grad-L*(z0@grad)
        if cnt<=2 or cnt%10==0:
            report('eval',cnt,'val',val,'gn',la.norm(gproj),'Fgap',L@grad/(L@L)-la.norm(gproj),'min',[(round(float(b.last[0]),8),b.neg.shape[1]) for b in B])
        return .5*val,gproj
    res=opt.minimize(cost,z0,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,ftol=1.e-15,gtol=1.e-12,maxcor=40))
    val,g=cost(res.x);print(res.message,val,la.norm(g))
    y=W@(res.x+z0*(1-res.x@L))
    h=o.contract(sum(b.back(b.neg@b.neg.conj().T) for b in B))
    c=-h@(W@L)/(L@L)
    r=W.T@(h+c*o.I)
    report('c',c,'r',la.norm(r),'lower',c-la.norm(r),'min',[(b.last[0],b.neg.shape[1]) for b in B])
    dic={'y':y,'c':c,'p':p[:rank]}
    if c>la.norm(r):
        l=la.solve_triangular(R[:rank,:rank],Q[:,:rank].T@(h+c*o.I))
        coef=np.zeros(A.shape[1]);coef[p[:rank]]=l
        dic['coef']=coef/c
        print('residual',la.norm(A@coef-h-c*o.I)/c,'coeff_max',np.max(abs(coef))/c)
        for b in B:dic['B%dq%d'%(b.b,b.q)]=b.neg/np.sqrt(c)
    np.savez('z%d_t%d.npz'%(n,t),**dic)
if __name__=='__main__':
    n=int(sys.argv[1]);t=int(sys.argv[2])
    optimize(n,t)
