"""Constrained Newton-CG updates for a Gram decomposition at the exact Klein target."""
from klein import *
import gzip,json
def adjust(t,L,steps,rounds,path=None):
    B,v=assemble(t,L/1e6)
    Z=np.load(path or 'klein%d_%d.npz'%(t,L))
    for i,q in enumerate(B):q.F=Z['F%d'%i].copy()
    def err():
        return sum(q.back(q.F@q.F.T,len(v)) for q in B)-v
    def jac(x):
        ans=[]
        for q in B:
            Z=q.full(x)@q.F
            ans.append(Z-q.K@(q.K.T@Z))
        return ans
    def apply(x):
        a=np.zeros_like(x)
        for q,d in zip(B,jac(x)):
            R=d@q.F.T;a+=q.back(R+R.T,len(x))
        return a
    for l in range(rounds):
        g=err();e=la.norm(g);say('initial',e)
        x=np.zeros_like(g);r=-g;s=r.copy()
        best=e,x.copy(),0
        for j in range(steps):
            p=apply(s);prev=r@r;h=prev/(s@p)
            x+=h*s;r-=h*p
            if la.norm(r)<best[0]:best=la.norm(r),x.copy(),j
            if j in (0,2,5) or (j+1)%200==0:say('cg',j,la.norm(r),best[0],la.norm(x))
            if best[0]<max(min(e*1e-4,5e-13),3e-14):break
            s=r+(r@r/prev)*s
        e0,x,i=best;r=apply(x);d=jac(x)
        f=sum(q.back(w@w.T,len(v)) for q,w in zip(B,d))
        a=1.
        while a>1e-5 and la.norm(g+a*r+a*a*f)>=e:a*=.5
        if a<1e-5:break
        for q,w in zip(B,d):
            q.F+=a*w;q.F-=q.K@(q.K.T@q.F)
        e1=la.norm(err())
        say('chosen',i,e0,la.norm(f),'step',a,e1)
        if e1<5e-13:break
    D=2**50
    def export(q,Z):return [[int(round(v)) for v in row] for row in Z*(D*q.k[:,None])]
    say('final',la.norm(err()))
    np.savez('klein_fit%d_%d.npz'%(t,L),**{'F%d'%j:q.F for j,q in enumerate(B)})
    out=dict(t=t,L=L,D=D,blocks=[(q.q,export(q,q.F),export(q,q.K)) for q in B])
    with gzip.GzipFile('klein%d_%d.json.gz'%(t,L),'wb',mtime=0) as f:
        f.write(json.dumps(out,separators=(',',':')).encode())
if __name__=='__main__':adjust(*map(int,sys.argv[1:5]),*sys.argv[5:])
