"""Export rounded factors for parity-restricted certificates."""
from parity_search import *
import gzip,json
def pack(which,t,L,source=None):
    D=2**40
    o,B=prepare_parity(which,t)
    data=np.load(source or 'parity_%s_t%d_%d.npz'%(which,t,L))
    y=data['y'];squares=[]
    def scale(i):
        return np.sqrt(factorial(len(i))//prod(factorial(q) for q in Counter(i).values())
                       *prod(o.sizes[k] for k in i))
    H=o.C-L*1e-6*o.I
    for j0,b in enumerate(B):
        if 'F%d'%j0 in data:
            F=data['F%d'%j0].copy()
            if not F.shape[1]:continue
        else:
            vals,W=la.eigh(b.full(y),driver='evd')
            good=vals>1e-13
            if not np.any(good):continue
            F=W[:,good]*np.sqrt(vals[good])
        H-=b.back(F@F.T)
        left=mons(o.n,t-b.b)[0];right=mons(o.n,b.b)[0]
        rows=[]
        for i,j,x in zip(b.i,b.j,F):
            h,k=left[i],right[j]
            rows.append([h,k,[int(round(z)) for z in x*(D*scale(h)*scale(k))]])
        squares.append([b.count,rows])
    say('packed',which,t,L,'norm',la.norm(H))
    out=dict(label=which,t=t,L=L,D=D,n=o.n,squares=squares)
    with gzip.GzipFile('parity_%s_%d.json.gz'%(which,L),'wb',compresslevel=7,mtime=0) as f:
        f.write(json.dumps(out,separators=(',',':')).encode())
if __name__=='__main__':pack(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),*sys.argv[4:])
