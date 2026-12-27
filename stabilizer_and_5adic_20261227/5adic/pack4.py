"""Search-side export of integer square factors for four order-four eigenspaces."""
from search4 import *
import json,gzip
def export(h,k,t=4,D=2**38):
    U,orbs,energy=data(h,k);n=len(orbs)
    C,I,B=prepare(U,t,energy)
    obj=np.load('ord4_10_real.npz' if (h,k,t)==(1,0,4) else 'ord4_%d%d_t%d.npz'%(h,k,t))
    Y=obj['y'].view(np.complex128).reshape(C.shape).real
    Y=.5*(Y+Y.T)
    L=round(10**6*float(obj['L']))
    def scale(m):
        return np.sqrt(factorial(len(m))//prod(factorial(v) for v in Counter(m).values())*
                       prod(len(orbs[i]) for i in m))
    squares=[];G=C.real-(L/10**6)*I
    for q in B:
        v,W=la.eigh(q.apply(Y),driver='evd')
        ok=v>1e-13
        if not np.any(ok):continue
        A=W[:,ok]*np.sqrt(v[ok])
        G-=q.back(A@A.T).real
        R=[]
        left=mons(n,t-q.b)[0];right=mons(n,q.b)[0]
        for i,j,a in zip(q.i,q.j,A):
            x,y=left[i],right[j]
            R.append((x,y,[int(round(s)) for s in a*(D*scale(x)*scale(y))]))
        squares.append(R)
    say('n',n,'L',L,'pre-export norm',la.norm(G))
    return dict(kind=h,k=k,D=D,t=t,n=n,L=L,squares=squares)
if __name__=='__main__':
    for k in sys.argv[1:] or ['00','01','10','11']:
        x=export(int(k[0]),int(k[1]),int(k[2:]) if len(k)>2 else 4)
        with gzip.GzipFile('order4_%s.json.gz'%k,'wb',compresslevel=7,mtime=0) as f:
            f.write(json.dumps(x,separators=(',',':')).encode())
