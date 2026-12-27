"""Numerical only. Check the marginal-purity relaxation on a single invariant split."""
from realrank_search import *
def cut(mode,ref,h):
    bars,q,perms=setting(mode)
    ph=np.array(primes,np.uint64)[np.array(perms)]
    ids={}
    for i,k in enumerate(ref):ids.update(dict.fromkeys(np.prod(ph[:,decode(k)],axis=1,dtype=np.uint64).tolist(),i))
    K=Counter()
    for i,j,k,l in product(range(5),repeat=4):
        a=[bars[i*5+j],k*5+j,bars[k*5+l],i*5+l]
        K[prod(primes[u] for u in a)]+=1
    factors=[primes[j]*primes[bars[j]] for j in range(25)]
    D=Counter(a*b for a,b in product(factors,repeat=2));z=np.zeros(len(h))
    for a,r in K.items():
        for b,v in D.items():z[ids[a*b]]+=r*v
    return z*h
def attempt(mode,L,alpha,steps):
    B,c,I,ref,h,_,_=setup(mode)
    pi=cut(mode,ref,h)
    assert abs(c@pi)>1
    v=c-I*L-alpha*(pi-I/2)
    cnt=0
    def fun(y):
        nonlocal cnt
        cnt+=1;p=0.;g=-v.copy()
        for b in B:
            f,a=b.cone(y);g+=a;p+=f
        val=p/2-y@v
        if cnt in (1,5,10) or cnt%30==0:say(cnt,'cost',val,'norm',la.norm(y),'resid',la.norm(g),'ratio',y@c/(y@I),'pi',y@pi/(y@I))
        if la.norm(y)>2e6:raise ArithmeticError("large dual")
        return val,g
    try:r=opt.minimize(fun,v,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,maxcor=50,ftol=1e-16,gtol=1e-12))
    except ArithmeticError as e:say('stop',e);return
    say('complete',la.norm(fun(r.x)[1]))
    np.savez('pcut_%s_%d.npz'%(mode,round(alpha*1e6)),y=r.x,L=L,alpha=alpha)
if __name__=='__main__':attempt(sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]))
