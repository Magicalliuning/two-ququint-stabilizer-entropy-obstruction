"""Numerical restricted SOS on parity eigenspaces. Positive physical labels folded by sign.
The unrestricted 25-variable moment relaxation is never used.
"""
from sector_sos import *
from check4 import purity as pure_integer
from sweep import original
from itertools import combinations_with_replacement
from math import gcd
def parity(which):
    V=list(product(range(5),repeat=2))
    def rep(x,y):
        return min((x,y),((-x)%5,(-y)%5 if which=='even' else y))
    reps=sorted(set(rep(*p) for p in V));n=len(reps)
    mapping={p:(reps.index(rep(*p)),1) for p in V}
    sizes=list(Counter(i for i,j in mapping.values())[i] for i in range(n))
    if which=='even':
        perms=sorted({tuple(reps.index(rep((a*x+b*y)%5,(c*x+d*y)%5)) for x,y in reps)
                      for a,b,c,d in product(range(5),repeat=4) if (a*d-b*c)%5})
        E=np.array([(x*x,y*y,x*y) for x,y in reps])%5
    elif which=='half':
        perms=sorted({tuple(reps.index(rep(a*x%5,(b*y+c)%5)) for x,y in reps)
                     for a,b,c in product(range(5),repeat=3) if (a*b)%5})
        E=np.array([(x*x,y*y,y) for x,y in reps])%5
    else:raise ValueError(which)
    return mapping,sizes,np.array(perms,np.int32),E
def normsum(v,E):
    return np.array([sum((E[i] for i in m),start=np.zeros(E.shape[1],int))%5 for m in v],np.int32)
def code(E):
    return E@(5**np.arange(E.shape[-1],dtype=np.int32))
def induced(x,perms):
    d={v:i for i,v in enumerate(x)}
    return np.array([[d[tuple(sorted(w))] for w in p[np.array(x,dtype=np.int32)]] for p in perms],np.int32)
class Orbit:
    def __init__(self,which,t=4):
        self.t=t;self.which=which
        self.mapping,self.sizes,perms,E=parity(which)
        self.n=n=len(E);self.E=E;self.perms=perms
        self.m,self.weight,self.midx=mons(n,t)
        self.raw=np.array([prod(self.sizes[j] for j in m) for m in self.m])
        s=code(normsum(self.m,E));d=len(s)
        if d>20000:raise ValueError('size')
        self.i,self.j=i,j=np.nonzero(s[:,None]==s)
        # Encode all GL and transpose orbits on the admissible moment entries.
        can=np.full(len(i),d*d,np.int64)
        for p in induced(self.m,perms):
            x=p[i].astype('int64');y=p[j]
            can=np.minimum(can,np.minimum(d*x+y,d*y+x))
        self.ref,self.ri,self.sz=np.unique(can,return_inverse=True,return_counts=True)
        self.w=1/np.sqrt(self.sz[self.ri])
        self.idx=np.full((d,d),-1,np.int32)
        self.idx[i,j]=np.arange(len(i))
        self.d=len(self.ref)
        self.I=self.contract((i==j).astype(float))
        say('sector',which,'t',t,'perm',len(perms),'n',n,'d',d,'admissible',len(i),'orbit',self.d)
        self.C=self.objective()
    def contract(self,v):
        return np.bincount(self.ri,v*self.w,minlength=self.d)
    def objective(self):
        C=np.zeros(len(self.i))
        n=self.n;t=self.t
        W=self.raw*self.weight
        P=pure_integer(self.mapping,self.sizes,4)
        T=comb(n,4,t-4)
        idx=mons(n,4)[2]
        ii,jj,pp=zip(*((idx[a],idx[b],q) for (a,b),q in P.items() if q))
        for l,m in enumerate(mons(n,t-4)[0]):
            i=T[list(ii),l];j=T[list(jj),l];ir=self.idx[i,j]
            assert np.min(ir)>=0
            k=prod(self.sizes[r] for r in m)*mons(n,t-4)[1][l]
            np.add.at(C,ir,(k*np.array(pp))/np.sqrt(W[i]*W[j]))
        c=self.contract(C)
        assert la.norm(C-c[self.ri]*self.w)<1e-8
        rng=np.random.default_rng(655)
        for _ in range(4):
            z=rng.normal(size=n)+1j*rng.normal(size=n)
            z/=la.norm(z)
            h=np.prod(z[np.array(self.m)],axis=1)*np.sqrt(self.weight)
            y=self.contract((h[self.i]*h[self.j].conj()).real)
            w=np.zeros(25,complex)
            for (x,b),(i,s) in self.mapping.items():
                w[x+5*b]=s*z[i]/np.sqrt(self.sizes[i])
            assert abs(self.I@y-1)<1e-10 and abs(original(w)[0]-c@y)<1e-10
        return c
class Sector:
    def __init__(self,o,b,i,j,q,count):
        self.count=count;self.b=b;self.i=i;self.j=j;self.q=q
        t=o.t;n=o.n
        T=comb(n,t-b,b)
        K=T[i[:,None],j]
        Y=o.idx[K,K.T]
        assert np.all(Y>=0)
        m=mons(n,t-b)[1][i]*mons(n,b)[1][j]
        self.d=len(i)
        self.a=o.ri[Y.ravel()]
        self.w=np.sqrt((m[:,None]*m)/(o.weight[K]*o.weight[K.T])).ravel()*o.w[Y.ravel()]
        self.size=o.d
    def full(self,x):
        return (self.w*x[self.a]).reshape(self.d,self.d)
    def back(self,A):
        return np.bincount(self.a,self.count*self.w*A.ravel(),minlength=self.size)
    def cone(self,w):
        H=self.full(w)
        v,V=la.eigh(H,driver='evd',overwrite_a=True,check_finite=False)
        r=np.count_nonzero(v>0)
        self.F=V[:,len(v)-r:]*np.sqrt(v[len(v)-r:])
        return self.count*np.sum(v[v>0]**2),self.back(self.F@self.F.T)
def pieces(o,b):
    t=o.t;n=o.n
    A=mons(n,t-b)[0];B=mons(n,b)[0]
    E=o.E
    W=code((normsum(A,E)[:,None,:]-normsum(B,E))%5)
    pairs=[];seen=set()
    for q in np.unique(W):
        if q in seen:continue
        i,j=np.nonzero(W==q)
        e=np.bincount(A[i[0]],minlength=n)-np.bincount(B[j[0]],minlength=n)
        images=set(int(x) for x in code(np.einsum('i,pik->pk',e,E[o.perms])%5))
        assert q in images and not seen&images
        seen.update(images)
        pairs.append(Sector(o,b,i,j,q,len(images)))
    assert sum(Q.d*Q.count for Q in pairs)==W.size
    assert la.norm(sum(Q.back(Q.full(o.C)) for Q in pairs)-o.C)<1e-9
    say('b',b,'dimensions',[(int(Q.q),Q.count,Q.d) for Q in pairs])
    return pairs
def prepare_parity(which,t):
    o=Orbit(which,t)
    B=[q for b in range(t//2+1) for q in pieces(o,b)]
    return o,B
def run(which,t,L,steps):
    o,B=prepare_parity(which,t)
    v=o.C-L*o.I
    cnt=0
    def cost(y):
        nonlocal cnt
        cnt+=1
        h=0.;g=-v.copy()
        for Q in B:
            a,b=Q.cone(y);h+=a;g+=b
        f=.5*h-y@v
        if cnt in (1,2,5) or cnt%25==0:
            say(cnt,'f',f,'|g|',la.norm(g),'norm',la.norm(y),'norm trace',y@o.I,
                'ranks',[Q.F.shape[1] for Q in B])
        if la.norm(y)>5e8:raise ArithmeticError('large dual')
        return f,g
    r=opt.minimize(cost,v,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,
                maxcor=60,gtol=1e-13,ftol=1e-15))
    f,g=cost(r.x)
    say(r.message,cnt,'error',la.norm(g),'lower',L-la.norm(g))
    path='parity_%s_t%d_%d.npz'%(which,t,round(1e6*L))
    np.savez(path,y=r.x,L=L,r=g)
if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]))
