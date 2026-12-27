"""Fixed by both local parity and conjugation, in the passive Fourier basis.
Find a Gram representation vanishing on eighty extremizers."""
from real_search import *
def rays():
    w=np.exp(2j*np.pi/5)
    U=[]
    i,j=np.indices((5,5))
    for side,a,sg in product(range(2),[1,2],[1,-1]):
        z=w**((a*i*i*j+sg*a*j*j*j)%5)/5
        if side:z=np.fft.fft(z,axis=0,norm='ortho')
        assert abs(original(z.T.ravel())[0]-49/625)<1e-12
        u=np.concatenate((z[0],z[1]+z[2],z[1]-z[2]))
        assert abs(la.norm(u)-1)<1e-14 and la.norm(u.conj()-u[[bar(i,3) for i in range(15)]])<1e-12
        U.append(u)
    return np.array(U).T
def projector(q,z):
    m=np.array([s[3] for s in q.data])
    X=np.prod(z[m],axis=1)*q.k[:,None]
    A=np.column_stack([X.real,X.imag])
    U,v,_=la.svd(A,full_matrices=False)
    assert v[7]>.001 and v[8]<1e-10
    q.K=U[:,:8].copy()
    say('proj',q.q,10*v[7]**2,10*v[0]**2)
def conj(q,A):
    U=q.K
    T=A@U
    return A-U@T.T-(T-U@(U.T@T))@U.T
def assemble(t,eps):
    B,c,I,ref,h=prepare(3,t)
    z=rays()
    v=c-(.0784+eps)*I
    for q in B:
        projector(q,z)
        v+=eps*q.back(q.K@q.K.T,len(I))
    return B,v
def run(t,micro,steps,path=None):
    B,v=assemble(t,micro/1e6)
    cnt=0
    def fun(y):
        nonlocal cnt
        cnt+=1;g=-v.copy();s=0.
        for q in B:
            H=conj(q,q.full(y))
            val,W=la.eigh(H,driver='evd',overwrite_a=True,check_finite=False)
            idx=val>1e-11
            q.F=W[:,idx]*np.sqrt(val[idx])
            q.F-=q.K@(q.K.T@q.F)
            s+=q.mult*(val[idx]@val[idx])
            g+=q.back(q.F@q.F.T,len(y))
        f=.5*s-y@v
        if cnt in [1,2,4,8] or cnt%25==0:
            say('it',cnt,'f',f,'resid',la.norm(g),'ynorm',la.norm(y),'ranks',[q.F.shape[1] for q in B])
        if la.norm(y)>1e8:raise ArithmeticError('large dual')
        return f,g
    x0=np.load(path)['y'] if path else v
    R=opt.minimize(fun,x0,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,maxcor=60,ftol=1e-15,gtol=1e-13))
    f,g=fun(R.x);say('done',R.message,la.norm(g))
    np.savez('klein%d_%d.npz'%(t,micro),y=R.x,**{'F%d'%i:q.F for i,q in enumerate(B)})
if __name__=='__main__':run(*map(int,sys.argv[1:4]),*sys.argv[4:])
