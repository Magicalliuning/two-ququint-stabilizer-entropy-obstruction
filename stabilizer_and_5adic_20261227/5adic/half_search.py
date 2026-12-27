"""Restricted (3,2) factors on the 15-complex-dimensional local even sector."""
from parity_search import *
def prepare(t=5):
    o=Orbit('half',t)
    B=pieces(o,2)
    return o,B
def solve(target,steps,path=None):
    o,B=prepare()
    v=o.C-o.I*(target/1e6)
    n=0
    def val(y):
        nonlocal n
        n+=1;c=0.;r=-v.copy()
        for h in B:
            p,d=h.cone(y);c+=p;r+=d
        f=c/2-y@v
        if n in (1,5,10,20) or n%40==0:
            say(n,'f',f,'error',la.norm(r),'dual',la.norm(y),'trace',y@o.I,'ranks',[h.F.shape[1] for h in B])
        if la.norm(y)>2e7:raise ArithmeticError('large dual')
        return f,r
    y=np.load(path)['y'] if path else v
    a=opt.minimize(val,y,jac=True,method='L-BFGS-B',options={'maxiter':steps,'maxcor':65,'ftol':1e-16,'gtol':1e-13})
    f,g=val(a.x)
    say('finish',a.message,la.norm(g),'norm-based lower',target/1e6-la.norm(g))
    np.savez('half_%d.npz'%target,y=a.x,L=target,g=g)
if __name__=='__main__':solve(*map(int,sys.argv[1:3]),*sys.argv[3:])
