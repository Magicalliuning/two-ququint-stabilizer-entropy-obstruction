"""Explore the degree-eight pure-state bound in a restricted eigenspace."""
from zauner import *
def objective(o):
    n=o.n;t=o.t;assert t==4
    B=combine(n,2,2)
    C=np.zeros(len(o.i),dtype=complex)
    for (u,v),h in zip(hs.h,hs.equations(n)):
        w=(1+(u!=Z))*(1+(v!=Z))*(1 if u==v==Z else 3)
        for a,b,c in h:
            for i,j,d in h:
                l=B[a,j];r=B[b,i]
                idx=o.id[l,r]
                assert idx>=0
                C[idx]+=c*d.conjugate()*w/(26**2*np.sqrt(o.M[l]*o.M[r]))
    return o.contract(C)+o.I/13.
def pure(z):
    n=len(z);v={}
    for x,(j,k) in coords.items():
        v[x]=0. if j>=n else z[j]*(np.exp(2j*np.pi*k/3) if n==8 else 1)/np.sqrt(1 if j==8 else 3)
    B=np.array([[v[add(x,u)]*v[add(x,u,-1)] for x in G] for u in G])
    return float(la.norm(B.conj().T@B)**2)
def direct(n):
    o,A,pairs,B=prepare(n,4);c=objective(o)
    for _ in range(5):
        y,z=o.random();p=pure(z)
        assert abs(p-c@y)<1e-11,(p,c@y)
    report('objective',c@o.I/(o.I@o.I),la.norm(c))
    return o,c,B
def fit(n,target=49/625,steps=200):
    o,c,B=direct(n);diff=c-target*o.I
    cnt=0
    def cost(y):
        nonlocal cnt
        cnt+=1
        if la.norm(y)>1e11: raise ArithmeticError("unbounded iteration")
        f=o.expand(-y)
        gg=0;vv=0
        for Q in B:
            v,g=Q.cone(f);vv+=v;gg-=g
        grad=o.contract(gg)-diff
        val=.5*vv-y@diff
        if cnt in [1,2,5,10] or cnt%50==0:
            report('eval',cnt,'f',val,'gn',la.norm(grad),'ny',la.norm(y),'tr',-y@o.I,'primal',y@c/(y@o.I),'ranks',[Q.neg.shape[1] for Q in B])
        return val,grad
    y0=np.load(sys.argv[4])["y"] if len(sys.argv)>4 else diff
    res=opt.minimize(cost,y0,jac=True,method='L-BFGS-B',options={'maxiter':steps,'gtol':1e-14,'ftol':1e-16,'maxcor':60})
    val,g=cost(res.x)
    report(res.message,val,la.norm(g))
    print('residual lower',target-la.norm(g))
    data=dict(y=res.x,tar=target,res=g)
    for b in B:data['B%dq%d'%(b.b,b.q)]=b.neg
    np.savez('bd%d_%d.npz'%(n,round(target*10**9)),**data)
if __name__=='__main__':fit(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]))
