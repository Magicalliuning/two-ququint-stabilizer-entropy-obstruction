"""<worker-node>, correct the projected residual by Gauss-Newton on square factors."""
from exchange_search import *
import json,gzip
def refine(L,steps,cycles):
    o,B,proj,A=prepare()
    v=proj(o.C-o.I*L/1e6)
    y=np.load('exchange_%d.npz'%L)['y']
    for b in B:b.cone(y)
    def residual():return proj(sum(b.back(b.F@b.F.T) for b in B))-v
    def apply(x):
        z=proj(x);r=np.zeros_like(z)
        for b in B:
            p=(b.full(z)@b.F)@b.F.T
            r+=b.back(p+p.T)
        return proj(r)
    g=residual()
    for j in range(cycles):
        say('cycle',j,'error',la.norm(g))
        if la.norm(g)<1e-8:break
        x=np.zeros_like(g);r=-g;h=r.copy();best=la.norm(g),x.copy(),0
        for i in range(steps):
            d=apply(h);rho=r@r;alpha=rho/(h@d)
            x+=alpha*h;r-=alpha*d
            er=la.norm(r)
            if er<best[0]:best=er,x.copy(),i
            if i<2 or (i+1)%60==0:say('cg',i,er,'best',best[0])
            if er<max(la.norm(g)*1e-4,1e-9):break
            h=r+(r@r/rho)*h
        x=proj(best[1]);gx=[b.full(x)@b.F for b in B]
        corr=apply(x);err2=proj(sum(b.back(d@d.T) for b,d in zip(B,gx)))
        a=1.
        while a>2**-20 and la.norm(g+a*corr+a*a*err2)>=la.norm(g):a/=2
        for b,d in zip(B,gx):b.F+=a*d
        g=residual();say('step',a,'error',la.norm(g))
    D=2**40
    def scale(i):return np.sqrt(factorial(len(i))//prod(factorial(q) for q in Counter(i).values())*prod(o.sizes[k] for k in i))
    squares=[]
    for b in B:
        if not b.F.shape[1]:continue
        left=mons(o.n,4-b.b)[0];right=mons(o.n,b.b)[0]
        rows=[]
        for i,j,x in zip(b.i,b.j,b.F):
            h,k=left[i],right[j]
            rows.append([h,k,[int(round(z)) for z in x*(D*scale(h)*scale(k))]])
        squares.append([b.count,rows])
    out=dict(label="exchange",t=4,L=L,D=D,n=o.n,squares=squares)
    with gzip.GzipFile('exchange_%d.json.gz'%L,'wb',compresslevel=6,mtime=0) as f:f.write(json.dumps(out,separators=(',',':')).encode())
if __name__=='__main__':refine(*map(int,sys.argv[1:4]))
