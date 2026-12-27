"""Floating-point search for quantitative order-5 pure-sector SOS witnesses."""
from itertools import product,combinations_with_replacement
from functools import lru_cache
from collections import Counter
from math import prod,factorial
import time,sys
import numpy as np
from scipy import optimize as opt,linalg as la
start=time.time()
def say(*args):print(round(time.time()-start,3),*args,flush=True)
def regular5(k,c):
    # U|x,y> = omega^(x^2) |x+y,y+c>
    # U^5 = omega^(c^2). For c=1 take the eigenvalue exp(2pi i/25).
    coord={};orbits=[]
    for p in sorted(product(range(5),repeat=2),key=lambda p:(p[1],p[0]) if c else p):
        if p in coord:continue
        x,y=p;l=0;r=0;vals=[]
        while True:
            vals.append(((x,y),(5*l-(5*k+c*c)*r)%25))
            l+=x*x;r+=1
            x,y=(x+y)%5,(y+c)%5
            if (x,y)==p:break
        if (5*l-(5*k+c*c)*r)%25:
            assert r==1
            continue
        for w,m in vals:
            coord[w]=(len(orbits),m)
        orbits.append(vals)
    U=np.zeros((25,len(orbits)),complex)
    for i,T in enumerate(orbits):
        for (x,y),m in T:U[x+5*y,i]=np.exp(2j*np.pi*m/25)/np.sqrt(len(T))
    assert la.norm(U.conj().T@U-np.eye(len(orbits)))<1e-12
    return U,orbits
@lru_cache(None)
def mons(n,d):
    m=list(combinations_with_replacement(range(n),d))
    w=[factorial(d)//prod(factorial(q) for q in Counter(i).values()) for i in m]
    return m,np.array(w,dtype=float),{x:i for i,x in enumerate(m)}
@lru_cache(None)
def comb(n,a,b):
    idx=mons(n,a+b)[2]
    return np.array([[idx[tuple(sorted(x+y))] for y in mons(n,b)[0]] for x in mons(n,a)[0]],np.int32)
def objective(U):
    from sweep import ip,im,wt,original
    n=U.shape[1];v,W,_=mons(n,4);g,_,idx=mons(n,2)
    B=np.zeros((len(g),25,13),complex)
    for i in range(n):
        for j in range(n):
            B[idx[tuple(sorted((i,j)))]]+=U[ip,i]*U[im,j]*wt
    # For h_uv=B[:,u]^dagger B[:,v], get coefficients bar(m_i) m_j.
    h=np.einsum('ixu,jxv->uvij',B.conj(),B,optimize=True).reshape(169,-1)
    # P=sum |h_uv|^2. bar indices i,l and holomorphic j,k.
    H=(h.T@h.conj()).reshape((len(g),)*4).transpose(0,3,1,2)
    R=comb(n,2,2).ravel()
    O=np.zeros((len(v),len(v)),complex)
    np.add.at(O,(R[:,None],R),H.reshape(R.size,R.size))
    C=O/np.sqrt(W[:,None]*W)
    assert la.norm(C-C.conj().T)<1e-9
    rng=np.random.default_rng(81)
    for _ in range(5):
        z=rng.normal(size=n)+1j*rng.normal(size=n);z/=la.norm(z)
        m=np.prod(z[np.array(v)],axis=1)*np.sqrt(W)
        assert abs(np.vdot(m,C@m)-original(U@z)[0])<1e-10
    return C
def extend(C,n,t):
    if t==4:return C
    M4=mons(n,4)[1];M=mons(n,t)[1]
    D=comb(n,4,t-4)
    O=np.zeros((len(M),len(M)),complex)
    for i,h in enumerate(mons(n,t-4)[1]):
        m=D[:,i];l=np.sqrt(M4*h/M[m])
        O[np.ix_(m,m)]+=C*l[:,None]*l
    return O
class Block:
    def __init__(self,n,t,b,s):
        A=mons(n,t-b)[1];B=mons(n,b)[1];C=mons(n,t)[1]
        i,j=np.indices((len(A),len(B))).reshape(2,-1)
        i,j=i[s],j[s]
        m=A[i]*B[j]
        T=comb(n,t-b,b)[i[:,None],j]
        self.w=np.sqrt((m[:,None]*m)/(C[T]*C[T.T])).ravel()
        self.idx=(T*len(C)+T.T).ravel()
        self.d=len(i);self.n=len(C)
        self.b=b;self.i=i;self.j=j
    def apply(self,Y):
        return (self.w*Y.ravel()[self.idx]).reshape(self.d,self.d)
    def back(self,H):
        v=H.ravel()*self.w
        w=np.bincount(self.idx,v.real,minlength=self.n**2)+1j*np.bincount(self.idx,v.imag,minlength=self.n**2)
        return w.reshape(self.n,self.n)
    def negpart(self,Y):
        h=self.apply(Y)
        ev,V=la.eigh(h,driver='evd',check_finite=False,overwrite_a=True)
        rank=np.count_nonzero(ev<0)
        self.F=V[:,:rank]*np.sqrt(-ev[:rank])
        return np.sum(ev[:rank]**2),self.back(self.F@self.F.T.conj())
def prepare(U,t,weights=None):
    n=U.shape[1]
    C=extend(objective(U),n,t)
    if weights is None:weights=np.zeros(n,dtype=int)
    I=np.eye(len(C));assert la.norm(C-C.T.conj())<1e-9
    B=[]
    for b in range(t//2+1):
        def energy(d):return np.array([sum(weights[i] for i in m)%5 for m in mons(n,d)[0]])
        vals=(energy(t-b)[:,None]-energy(b)).ravel()%5
        for h in np.unique(vals):
            s=np.where(vals==h)[0]
            B.append(Block(n,t,b,s))
    assert la.norm(sum(Q.back(Q.apply(C)) for Q in B)-len(range(t//2+1))*C)<1e-8
    say('n',n,'t',t,'size',C.shape,'blocks',[Q.d for Q in B])
    return C,I,B
def re(X):
    return np.ascontiguousarray(X).view(np.float64).ravel()
def fit(C,I,B,L,steps,out):
    cnt=0;M=C-L*I
    def obj(y):
        nonlocal cnt
        cnt+=1
        H=y.view(np.complex128).reshape(C.shape)
        H=(H+H.conj().T)*.5
        value=0;G=-M.copy()
        for Q in B:
            v,h=Q.negpart(-H)
            value+=v;G+=h
        G=(G+G.T.conj())*.5
        v=.5*value-y@re(M)
        if cnt<3 or cnt%20==0:
            say(cnt,'f',v,'|G|',la.norm(G),'norm',la.norm(H),'ranks',[Q.F.shape[1] for Q in B])
        if la.norm(H)>1e7:raise ArithmeticError("unstable dual")
        return v,re(G)
    y=opt.minimize(obj,re(M.copy()),jac=True,method='L-BFGS-B',
                   options=dict(maxiter=steps,maxcor=60,ftol=1e-15,gtol=1e-14))
    v,g=obj(y.x)
    say(y.message,'eval',cnt,'residual',la.norm(g),'bound',L-la.norm(g))
    data=dict(L=L,y=y.x,R=g)
    for j,Q in enumerate(B):data['F%d'%j]=Q.F
    np.savez(out,**data)
def problem(k,c,t):
    U,orbits=regular5(k,c)
    weights=np.array([h[0][0][1] for h in orbits],int) if not c else None
    return prepare(U,t,weights)
if __name__=='__main__':
    k,c,t,steps=map(int,sys.argv[1:5])
    L=float(sys.argv[5]) if len(sys.argv)>5 else .079
    fit(*problem(k,c,t),L,steps,'ord5_%d%d_t%d.npz'%(k,c,t))
