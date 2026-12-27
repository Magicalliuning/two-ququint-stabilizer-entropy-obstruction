"""Floating search followup and integer export, separate from the checker."""
from realrank_search import *
import gzip,json
def refine(mode,L,steps,cycles,path=None):
    B,c,I,ref,h,proj,K=setup(mode)
    v=c-I*L/1e6
    data=np.load(path or 'realrank_%s_%d.npz'%(mode,L))
    for j,b in enumerate(B):
        if 'F%d'%j in data:b.F=data['F%d'%j].copy()
        else:b.cone(data['y'])
    def residual():return sum(b.back(b.F@b.F.T,len(c)) for b in B)-v
    def apply(x):
        z=proj(x);r=np.zeros_like(z)
        for b in B:
            p=(b.full(z)@b.F)@b.F.T
            r+=b.back(p+p.T,len(c))
        return proj(r)
    g=proj(residual())
    for j in range(cycles):
        say('cycle',j,'error',la.norm(g))
        if la.norm(g)<1e-8:break
        x=np.zeros_like(g);r=-g;h2=r.copy();best=la.norm(g),x.copy(),0
        for i in range(steps):
            d=apply(h2);rho=r@r;alpha=rho/(h2@d)
            x+=alpha*h2;r-=alpha*d
            er=la.norm(r)
            if er<best[0]:best=er,x.copy(),i
            if i<2 or (i+1)%50==0:say('cg',i,er,'best',best[0])
            if er<max(la.norm(g)*1e-5,1e-9):break
            h2=r+(r@r/rho)*h2
        x=proj(best[1]);gx=[b.full(x)@b.F for b in B]
        corr=apply(x);err2=proj(sum(b.back(d@d.T,len(c)) for b,d in zip(B,gx)))
        a=1.
        while a>2**-20 and la.norm(g+a*corr+a*a*err2)>=la.norm(g):a/=2
        for b,d in zip(B,gx):b.F+=a*d
        g=proj(residual());say('step',a,'error',la.norm(g))
    np.savez('rr_fixed_%s_%d.npz'%(mode,L),**{'F%d'%j:b.F for j,b in enumerate(B)})
    D=2**44;R=-residual();u=proj(R,True)
    say('residual',la.norm(R),'after alternating terms',la.norm(R-K@u),'multiplier norm',la.norm(u))
    alt=[[decode(k),int(round(D*t/s))] for k,t,s in zip(ref,u,h) if round(D*t/s)]
    squares=[]
    for b in B:
        if not b.F.shape[1]:continue
        rows=[]
        for (_,_,w,m),x in zip(b.data,b.F):
            rows.append([m,[int(round(z)) for z in x*(D*np.sqrt(w))]])
        squares.append([b.mult,rows])
    out=dict(label=mode,L=L,D=D,squares=squares,alternants=alt)
    with gzip.GzipFile('realrank_%s_%d.json.gz'%(mode,L),'wb',compresslevel=6,mtime=0) as f:f.write(json.dumps(out,separators=(',',':')).encode())
if __name__=='__main__':refine(sys.argv[1],*map(int,sys.argv[2:5]),*sys.argv[5:])
