"""Adjust local even parity SOS factors via a regularized normal system."""
from parity_search import *
def refine(L,steps,cycles,path=None):
    o,B=prepare_parity("half",5);c,I=o.C,o.I;v=c-I*(L/1e6)
    data=np.load(path or 'parity_half_t5_%d.npz'%L);y=data['y']
    for j,Q in enumerate(B):
        if 'F%d'%j in data:Q.F=data['F%d'%j]
        else:Q.cone(y)
    def residual():
        return sum(Q.back(Q.F@Q.F.T) for Q in B)-v
    def apply(x):
        z=np.zeros_like(x)
        for Q in B:
            if Q.F.shape[1]==0:continue
            R=(Q.full(x)@Q.F)@Q.F.T
            z+=Q.back(R+R.T)
        return z
    g=residual()
    for c in range(cycles):
        err=la.norm(g);say('initial',err)
        x=np.zeros_like(g);r=-g;h=r.copy()
        best=(err,x.copy(),0)
        for j in range(steps):
            a=apply(h)
            prev=r@r;s=prev/(h@a)
            x+=s*h;r-=s*a
            err2=la.norm(r)
            if err2<best[0]:best=err2,x.copy(),j
            if j in [0,2,5] or (j+1)%40==0:say('cg',j,err2,la.norm(x),'best',best[0])
            if err2<min(err*1e-4,1e-10):break
            h=r+(r@r/prev)*h
        err2,x,j=best;say('chosen',j,err2,la.norm(x))
        gx=[Q.full(x)@Q.F for Q in B]
        f=sum(Q.back(d@d.T) for d,Q in zip(gx,B))
        corr=apply(x)
        a=1.
        for k in range(15):
            if la.norm(g+a*corr+a*a*f)<err:break
            a*=.5
        for d,Q in zip(gx,B):Q.F+=a*d
        g=residual();say('step',a,la.norm(g),'quadratic error',la.norm(f))
        if a<1e-4 or la.norm(g)<1e-8:break
    np.savez('half_fixed_%d.npz'%L,y=y,**{'F%d'%j:Q.F for j,Q in enumerate(B)})
if __name__=='__main__':refine(*map(int,sys.argv[1:4]),*sys.argv[4:])
