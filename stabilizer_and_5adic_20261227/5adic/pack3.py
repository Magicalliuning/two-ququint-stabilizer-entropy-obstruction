"""Encode floating search output as a rational certificate. This producer is untrusted."""
from zauner import *
import json,gzip
def ring(x,D):
    b=2*np.imag(x)/np.sqrt(3)
    return [int(round((np.real(x)+b/2)*D)),int(round(b*D))]
def scale(m,n):
    return np.sqrt(prod(1 if i==8 else 3 for i in m)*factorial(len(m))//prod(factorial(m.count(x)) for x in set(m)))
def pack(n,D=2**32):
    t=4
    o,A,(H,I,J),blocks=prepare(n,t)
    z=np.load('z%d_t4.npz'%n)
    c=z['coef']
    if n==8:c=c[::2]+1j*c[1::2]
    m=mons(n,t-2)[0]
    out=dict(n=n,D=D,h=[],squares=[])
    for a,i,j,v in zip(H,I,J,c):
        u,w=hs.h[a];l=ring(v*scale(m[i],n)*scale(m[j],n),D)
        if any(l):out['h'].append([list(u),list(w),list(m[i]),list(m[j]),l])
    for b in blocks:
        V=z['B%dq%d'%(b.b,b.q)]
        if V.shape[1]==0:continue
        A=mons(n,t-b.b)[0];B=mons(n,b.b)[0]
        items=[]
        for i,j,x in zip(b.i,b.j,V):
            s=scale(A[i],n)*scale(B[j],n)
            items.append([list(A[i]),list(B[j]),[ring(u,s*D) for u in np.conj(x)]])
        out['squares'].append([b.mult,items])
    name='zauner%d.json.gz'%n
    with gzip.GzipFile(name,'wb',compresslevel=6,mtime=0) as f:
        f.write(json.dumps(out,separators=(',',':')).encode())
    report('wrote',name,os.stat(name).st_size)
if __name__=='__main__':
    for n in (8,9):pack(n)

