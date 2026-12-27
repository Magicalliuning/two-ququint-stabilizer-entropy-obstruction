"""Numerical restricted SOS. sign4=1 is antiunitary order four with local parity
square. sign4=0 is the real fixed space of conjugation."""
from real_sector import *
import numpy as np
from scipy import linalg as la,optimize as opt
from sweep import original
import sys,time
start=time.time()
def say(*v):print(round(time.time()-start,3),*v,flush=True)
class Block:
    def __init__(self,data,q,mult):
        self.q=q;self.mult=mult
        self.d=len(data);self.data=data
        a,b,w,x=zip(*data)
        p=np.array(a,np.uint64);r=np.array(b,np.uint64)
        self.codes=p[:,None]*r
        self.k=np.sqrt(np.array(w,float))
    def finish(self,num,weights):
        index=np.searchsorted(num,self.codes)
        assert np.all(num[index]==self.codes)
        del self.codes
        self.idx=weights[0][index].astype(np.int32)
        self.s=(self.k[:,None]*self.k)*weights[1][index]
        assert np.all(self.idx.T==self.idx)
        self.idx=self.idx.ravel();self.s=self.s.ravel()
    def full(self,y):
        return (self.s*y[self.idx]).reshape(self.d,self.d)
    def back(self,Y,n):
        return np.bincount(self.idx,self.mult*self.s*Y.ravel(),minlength=n)
    def cone(self,y):
        v,W=la.eigh(self.full(y),driver='evd',check_finite=False,overwrite_a=True)
        self.F=W[:,v>0]*np.sqrt(v[v>0])
        return self.mult*(v[v>0]@v[v>0]),self.back(self.F@self.F.T,len(y))
def numeric_check(sign4,t,P,N):
    rng=np.random.default_rng(4054)
    def vector(M):
        return np.array([decode(int(k)) for k in M],np.int32),np.array(list(M.values()))
    m,r=vector(P);j,a=vector(N);T=vectors(sign4)
    for k in range(3):
        z=rng.normal(size=15 if sign4 else 25)
        z/=la.norm(z)
        u=(np.fft.fft(z.reshape(3,5),axis=1,norm='ortho') if sign4 else
           np.fft.fft2(z.reshape(5,5),norm='ortho')).ravel()
        w=np.zeros(25,complex)
        for (x,y),row in T.items():
            w[x+5*y]=sum(u[h]*1j**i*v for h,i,v in row)/2
        val=(np.prod(u[m],axis=1)@r)/256
        direct=original(w)[0]
        assert abs(val-direct)<1e-10,(val,direct)
        assert abs(np.prod(u[j],axis=1)@a-1)<1e-12
def prepare(sign4,t):
    n=15 if sign4 else 25
    assert primes[n-1]**(2*t)<2**64
    d=coordinates(sign4,t)
    if sign4:qs=[((p,q),1 if q==0 else 4) for p,q in product(range(2),repeat=2)]
    else:qs=[((0,0),1),((0,1),24)]
    B=[Block(d[q],q,r) for q,r in qs]
    say('sector',sign4,'t',t,'sizes',[(b.q,b.d,b.mult) for b in B])
    numbers=np.unique(np.concatenate([b.codes.ravel() for b in B]))
    say('raw monomials',len(numbers))
    Y=np.array(primes,np.uint64)[np.array(perm(sign4))]
    ids={};wts=[];ref=[]
    for x in numbers.tolist():
        if x in ids:continue
        m=decode(x)
        images=set(np.prod(Y[:,m],axis=1,dtype=np.uint64).tolist())
        s=len(images);j=len(wts)
        ids.update(dict.fromkeys(images,j));wts.append((s,weight(m)));ref.append(x)
    s,w=np.array(wts).T
    h=1/np.sqrt(s*w);num=np.array([ids[k] for k in numbers.tolist()],np.int32)
    say('all admissible',len(ids),'orbits',len(wts))
    for b in B:b.finish(numbers,(num,h[num]))
    P,N=expand(sign4,t);numeric_check(sign4,t,P,N)
    def contract(C):
        ix=[ids[x] for x,v in C.items() if v]
        a=[v for x,v in C.items() if v]
        return np.bincount(ix,a,minlength=len(s))*h
    c=contract(P)/256;I=contract(N)
    r=np.random.default_rng(110).normal(size=len(I))
    assert la.norm(sum(b.back(b.full(r),len(I)) for b in B)-r)<1e-8
    say('checks pass','norms',la.norm(c),la.norm(I),'ratio',c@I/(I@I))
    return B,c,I,ref,h
def solve(sign4,t,L,steps,source=None):
    B,c,I,ref,h=prepare(sign4,t);v=c-I*L
    cnt=0
    def fun(y):
        nonlocal cnt
        cnt+=1
        g=-v.copy();p=0.
        for b in B:
            f,r=b.cone(y);g+=r;p+=f
        val=.5*p-y@v
        if cnt in [1,2,5,10,20] or cnt%30==0:
            say(cnt,'f',val,'gn',la.norm(g),'y',la.norm(y),'ratio',y@c/(y@I),'tr',y@I,'ranks',[b.F.shape[1] for b in B])
        if la.norm(y)>1e7:
            say('stopping large dual',la.norm(y),'ratio',y@c/(y@I))
            raise ArithmeticError
        return val,g
    try:
        y0=v if source is None else np.load(source)['y']
        r=opt.minimize(fun,y0,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,maxcor=55,ftol=1e-16,gtol=1e-13))
    except ArithmeticError:return
    f,g=fun(r.x)
    say('finished',r.message,'norm',la.norm(g),'lower',L-la.norm(g))
    np.savez('real%d_%d_%d.npz'%(sign4,t,round(L*1e6)),y=r.x,L=L,g=g)
if __name__=='__main__':solve(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),*sys.argv[5:])

