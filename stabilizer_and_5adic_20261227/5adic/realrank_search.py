"""<worker-node> numerical search on two rank-constrained antiunitary fixed spaces."""
from real_search import *
from check4 import purity,weights
from itertools import permutations,combinations
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
def setting(mode):
    assert mode in ['r','h']
    if mode=='r':
        bars=[5*(-x%5)+(-y%5) for x,y in V]
        q=V
        perms=[[5*((a*z[p])%5)+(b*z[1-p])%5 for z in V] for p,a,b in product([0,1],range(1,5),range(1,5))]
    else:
        bars=[5*y+x for x,y in V]
        q=[((x-y)%5,(x*x-y*y)%5) for x,y in V]
        perms=[[5*((a*z[p]+b)%5)+(a*z[1-p]+b)%5 for z in V] for p,a,b in product([0,1],range(1,5),range(5))]
    return bars,q,perms
def operator(ref,h,ids):
    # Sum of the unnormalized alternations over triples of first-mode slots.
    n=len(ref);data=[];ix=[];jx=[]
    for a,k in enumerate(ref):
        counts=Counter()
        for I in combinations(decode(k),3):
            x,y,z=I
            if x//5==y//5 or y//5==z//5 or len({x%5,y%5,z%5})<3:continue
            rest=k//(primes[x]*primes[y]*primes[z])
            X,Y,Z=x//5*5,y//5*5,z//5*5
            i,j,l=x%5,y%5,z%5
            counts[a]+=1
            for r,s,t,sign in ((i,l,j,-1),(j,i,l,-1),(l,j,i,-1),(l,i,j,1),(j,l,i,1)):
                m=rest*primes[X+r]*primes[Y+s]*primes[Z+t]
                counts[ids[m]]+=sign
        for b,c in counts.items():
            if c:ix.append(a);jx.append(b);data.append(c*h[b]/h[a])
    K=csr_matrix((data,(ix,jx)),shape=(n,n))
    assert la.norm((K-K.T).data)<1e-9
    m,ix=connected_components(K,directed=False)
    U=[];nf=0;maxblock=0
    for i in range(m):
        I=np.where(ix==i)[0]
        if len(I)==1 and K[I[0],I[0]]==0:continue
        z=K[I,:][:,I].toarray()
        d,R=la.eigh(z,check_finite=False)
        maxblock=max(maxblock,len(I))
        assert np.max(np.abs(d-d.round()))<1e-8 and d[0]>-1e-8
        mask=d>.5;nf+=np.sum(mask)
        U.append((I,R[:,mask],d[mask]))
    say('alternating operator',n,'rank',nf,'blocks',len(U),'largest',maxblock)
    def proj(x,inverse=False):
        y=x.copy() if not inverse else np.zeros_like(x)
        for i,A,d in U:
            if inverse:y[i]=A@((A.T@x[i])/d)
            else:y[i]-=A@(A.T@x[i])
        return y
    return proj,K
def setup(mode):
    bars,q,perms=setting(mode)
    Q=np.array(q);d=defaultdict(list)
    for m in combinations_with_replacement(range(25),4):
        a=tuple(np.sum(Q[list(m)],axis=0)%5)
        d[a].append((prod(primes[i] for i in m),prod(primes[bars[i]] for i in m),weight(m),m))
    seen=set();B=[]
    for a in sorted(d):
        if a in seen:continue
        rep=d[a][0][3]
        images=set(tuple(np.sum(Q[[p[i] for i in rep]],axis=0)%5) for p in perms)
        assert not images&seen
        seen|=images;B.append(Block(d[a],a,len(images)))
    say('blocks',mode,[(b.q,b.d,b.mult) for b in B])
    assert sum(b.d*b.mult for b in B)==20475
    numbers=np.unique(np.concatenate([b.codes.ravel() for b in B]))
    Y=np.array(primes,np.uint64)[np.array(perms)]
    ids={};wts=[];ref=[]
    for x in numbers.tolist():
        if x in ids:continue
        m=decode(x);images=set(np.prod(Y[:,m],axis=1,dtype=np.uint64).tolist())
        ids.update(dict.fromkeys(images,len(ref)));wts.append((len(images),weight(m)));ref.append(x)
    s,w=np.array(wts).T
    h=1/np.sqrt(s*w);num=np.array([ids[k] for k in numbers.tolist()],np.int32)
    say('admissible',len(ids),'orbits',len(wts))
    for b in B:b.finish(numbers,(num,h[num]))
    W=weights([1]*25,4)
    P=purity({x:(i,1)for i,x in enumerate(V)},[1]*25,4)
    c=np.zeros(len(h));I=c.copy()
    m={x:prod(primes[i] for i in x)for x in W}
    n={x:prod(primes[bars[i]] for i in x)for x in W}
    for (x,y),a in P.items():c[ids[m[x]*n[y]]]+=a
    for x,a in W.items():I[ids[m[x]*n[x]]]+=a
    c*=h;I*=h
    r=np.random.default_rng(110).normal(size=len(I))
    assert la.norm(sum(b.back(b.full(r),len(I)) for b in B)-r)<1e-8
    proj,K=operator(ref,h,ids)
    rng=np.random.default_rng(17)
    for _ in range(2):
        M=rng.normal(size=(5,2))
        if mode=='r':u=np.fft.fft2(M@rng.normal(size=(2,5)),norm='ortho')
        else:
            M=M+1j*rng.normal(size=M.shape);u=(M*[1,-1])@M.T.conj()
        u=u.ravel()/la.norm(u)
        assert la.norm(u[bars]-u.conj())<1e-8
        def moment(x):return prod(u[i] for i in decode(x)).real
        v=np.zeros_like(c)
        for x,j in ids.items():v[j]+=moment(x)
        v/=h*s
        assert la.norm(K@v)<1e-8 and la.norm(proj(v)-v)<1e-8
        assert abs(c@v-original(u)[0])<1e-9 and abs(I@v-1)<1e-9
    say('validated',mode,'norms',la.norm(c),la.norm(I))
    return B,c,I,ref,h,proj,K
def solve(mode,L,steps,source=None):
    B,c,I,ref,h,proj,K=setup(mode)
    v=proj(c-I*L)
    cnt=0
    def fun(y):
        nonlocal cnt
        cnt+=1;y=proj(y)
        g=-v.copy();p=0.
        for b in B:
            f,r=b.cone(y);g+=r;p+=f
        val=.5*p-y@v;g=proj(g)
        if cnt in [1,2,5,10,20] or cnt%30==0:
            say(cnt,'f',val,'gn',la.norm(g),'y',la.norm(y),'ratio',y@c/(y@I),'tr',y@I,'ranks',[b.F.shape[1] for b in B])
        if la.norm(y)>1e7:
            say('large dual',la.norm(y),'ratio',y@c/(y@I));raise ArithmeticError
        return val,g
    y0=v if source is None else np.load(source)['y']
    r=opt.minimize(fun,y0,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,maxcor=55,ftol=1e-16,gtol=1e-13))
    f,g=fun(r.x)
    say('finished',r.message,'norm',la.norm(g),'lower',L-la.norm(g))
    np.savez('realrank_%s_%d.npz'%(mode,round(L*1e6)),y=proj(r.x),L=L,g=g)
if __name__=='__main__':solve(sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),*sys.argv[4:])
