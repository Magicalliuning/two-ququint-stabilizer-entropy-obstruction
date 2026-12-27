"""Search-side only. Rounding the square factors; not needed by check5.py."""
from sector_sos import *
import gzip,json
def pack(k,c,scale=2**36):
    U,orbits=regular5(k,c);n=len(orbits)
    C,I,B=problem(k,c,4);data=np.load('ord5_%d%d_t4.npz'%(k,c))
    assert abs(data['L']-.079)<1e-12
    def norm(m):
        return np.sqrt(24//prod(factorial(t) for t in Counter(m).values()) if len(m)==4 else
                      factorial(len(m))//prod(factorial(t) for t in Counter(m).values()))*np.sqrt(prod(len(orbits[j]) for j in m))
    w=np.exp(2j*np.pi/5)
    def encode(y):
        b=y.imag/w.imag
        a=y.real-b*w.real
        return int(round(scale*a)),int(round(scale*b))
    blocks=[]
    for j,b in enumerate(B):
        F=data['F%d'%j]
        if F.shape[1]==0:continue
        left=mons(n,4-b.b)[0];right=mons(n,b.b)[0]
        rows=[]
        for i,l,q in zip(b.i,b.j,F):
            a,d=left[i],right[l]
            rows.append([a,d,[encode(t) for t in q.conj()*norm(a)*norm(d)]])
        blocks.append(rows)
    return dict(k=k,c=c,D=scale,n=n,squares=blocks)
if __name__=='__main__':
    out=[pack(k,c) for k,c in [(0,0),(1,0),(2,0),(0,1)]]
    with gzip.GzipFile('order5.json.gz','wb',compresslevel=7,mtime=0) as f:
        f.write(json.dumps(out,separators=(',',':')).encode())
