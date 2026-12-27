"""Degree ten (or eight) inside the invariant nine-variable sector.
Real Hermitian coefficient averaging plus split each Fourier weight into
simultaneous parity and Frobenius characters. Search only.
"""
from zauner_bound import *
def cost_vector(o):
    q=Orbit(9,4);p=q.expand(objective(q))
    t=o.t
    if t==4:return q.contract(p)
    R=combine(9,4,t-4)
    s=mons(9,t-4)[5]
    a=np.zeros(len(o.i))
    for j,w in enumerate(s):
        x=R[q.i,j];y=R[q.j,j];index=o.id[x,y]
        assert np.min(index)>=0
        a[index]+=p*w*np.sqrt(q.M[q.i]*q.M[q.j]/(o.M[x]*o.M[y]))
    val=o.contract(a)
    for _ in range(3):
        y,z=o.random()
        assert abs(val@y-pure(z))<1e-11
    return val
def char_orbs(o,b,q):
    n=o.n;t=o.t
    A,_,fa,ra,ea,ma=mons(n,t-b)
    B,_,fb,rb,eb,mb=mons(n,b)
    i,j=np.nonzero((ea[:,None]-eb)%5==q)
    d=len(i)
    # R^4 and Frobenius commuting involutions
    tab=np.zeros((len(A),len(B)),np.int32)-1
    tab[i,j]=np.arange(d)
    C=tab[fa[i],fb[j]]
    D=tab[ra[ra[ra[ra[i]]]],rb[rb[rb[rb[j]]]]]
    seq=np.arange(d,dtype=np.int32)
    assert np.all(C>=0) and np.all(D>=0) and np.array_equal(C[D],D[C])
    assert np.array_equal(C[C],seq) and np.array_equal(D[D],seq)
    T=np.array([seq,C,D,C[D]])
    sel=np.where(T.min(axis=0)==seq)[0]
    U=T[:,sel]
    for a,b0 in product((1,-1),repeat=2):
        signs=np.array([1,a,b0,a*b0])
        valid=~np.any((signs[:,None]==-1)&(U==sel),axis=0)
        V=U[:,valid];sizes=4//(V==V[0]).sum(axis=0)
        if V.size:
            yield (i,j,d),V,sizes,signs
class Piece:
    def __init__(self,o,b,q,g):
        (i,j,d),V,sizes,signs=g
        n=o.n;t=o.t;self.V=V;self.sizes=sizes;self.sg=signs
        self.q=q;self.b=b;self.mult=1 if not q else 4
        self.i=i;self.j=j
        r=V.shape[1];self.d=r
        A=combine(n,t-b,b)
        u,v=np.triu_indices(r);self.triu=u,v
        a=V[0,u];w=np.sqrt(sizes[u]*sizes[v])/4
        m=mons(n,t-b)[5][i]*mons(n,b)[5][j]
        data=[];rows=[];cols=[]
        for k,s in enumerate(signs):
            y=V[k,v]
            K=A[i[a],j[y]];L=A[i[y],j[a]]
            ind=o.id[K,L]
            assert ind.min()>=0
            data.append(w*s*o.w[ind]*np.sqrt(m[a]*m[y]/(o.M[K]*o.M[L])))
            cols.append(o.ri[ind]);rows.append(np.arange(len(u),dtype=np.int32))
        a=sp.coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),
                shape=(len(u),o.d)).tocsr()
        a.eliminate_zeros()
        self.A=a
        self.buf=np.empty((r,r))
        self.f=np.where(u==v,self.mult,2*self.mult).astype(np.float64)
    def full(self,x):
        Y=self.buf;u,v=self.triu
        Y[u,v]=Y[v,u]=self.A@x
        return Y
    def back(self,H):
        return self.A.T@(H[self.triu]*self.f)
    def cone(self,y):
        a,w=la.eigh(self.full(y),driver='evd',overwrite_a=True,check_finite=False)
        sel=a>0
        self.F=w[:,sel]*np.sqrt(a[sel])
        return self.mult*(a[sel]@a[sel]),self.back(self.F@self.F.T)
    def export(self):
        H=np.zeros((len(self.i),self.F.shape[1]))
        for k,sign in enumerate(self.sg):
            H[self.V[k]]+=sign*self.F*(np.sqrt(self.sizes)/4)[:,None]
        return H
def build(t):
    o=Orbit(9,t);c=cost_vector(o)
    B=[]
    for b in range(t//2+1):
        for q in [0,1]:
            Z=[Piece(o,b,q,g) for g in char_orbs(o,b,q)]
            B+=Z
            assert sum(z.d for z in Z)==len(Z[0].i)
            report('splits',b,q,[z.d for z in Z])
        r=np.random.default_rng(221+b).normal(size=o.d)
        assert la.norm(sum(z.back(z.full(r)) for z in B if z.b==b)-r)<1e-10
    report('ready',o.d)
    return o,c,B
def run(t,L,m,source=None):
    o,c,B=build(t)
    v=c-L*o.I;cnt=0
    path='z9_%s_%s.npz'%(t,round(L*1e6))
    def cost(y):
        nonlocal cnt
        cnt+=1
        h=0.;g=-v.copy()
        for Q in B:
            a,b=Q.cone(y);h+=a;g+=b
        f=.5*h-y@v
        ny=la.norm(y);tr=y@o.I
        if cnt in (1,2,5,10) or cnt%25==0:
            report('iter',cnt,'f',f,'g',la.norm(g),'norm',ny,'ratio',y@c/tr,'tr',tr,
               'ranks',[Q.F.shape[1] for Q in B])
        if ny>3e7:
            report('stopping divergent search',ny,y@c/tr)
            np.savez('div_'+path,y=y,L=L)
            raise ArithmeticError('large norm')
        if cnt%250==0:np.savez('warm_'+path,y=y,L=L)
        return f,g
    y0=v if source is None else np.load(source)['y']
    try:
        r=opt.minimize(cost,y0,jac=True,method='L-BFGS-B',options=dict(maxiter=m,maxcor=70,gtol=1e-14,ftol=1e-16))
    except ArithmeticError:return
    f,g=cost(r.x)
    report(r.message,cnt,'error',la.norm(g),'bound',L-la.norm(g))
    np.savez(path,y=r.x,L=L,g=g)
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),*sys.argv[4:])

