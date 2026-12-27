from search4 import *
def solve(kind,k,t,steps,L,name=None):
    C,I,B=task(kind,k,t)
    assert la.norm(C.imag)<1e-10
    M=C.real-L*I
    cnt=0
    def cost(x):
        nonlocal cnt
        cnt+=1
        H=x.reshape(C.shape)
        H=(H+H.T)*.5
        val=0;G=-M.copy()
        for q in B:
            v,Q=q.negpart(-H)
            val+=v;G+=Q.real
        g=(G+G.T)*.5
        w=.5*val-x@M.ravel()
        if cnt<=2 or cnt%30==0:
            say(cnt,'f',w,'|G|',la.norm(g),'norm',la.norm(H),'ranks',[Q.F.shape[1] for Q in B])
        if la.norm(H)>1e7:raise ArithmeticError('unstable dual')
        return w,g.ravel()
    y=opt.minimize(cost,M.ravel(),jac=True,method='L-BFGS-B',options=dict(maxiter=steps,maxcor=50,ftol=1e-15,gtol=1e-15))
    v,g=cost(y.x)
    say(y.message,'eval',cnt,'residual',la.norm(g),'bound',L-la.norm(g))
    np.savez(name or 'ord4_%d%d_t%d.npz'%(kind,k,t),L=L,y=re(y.x.astype(complex)),R=g)
if __name__=='__main__':
    solve(*map(int,sys.argv[1:5]),float(sys.argv[5]),*sys.argv[6:])
