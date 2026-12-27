"""Untrusted conversion of restricted SOS search data to integer square factors."""
from pack3 import *
def encode(n,t,T,path,name,D=2**40):
    o=Orbit(n,t)
    with np.load(path) as z:
        out=dict(n=n,D=D,t=t,target=T,squares=[])
        for a in range(t//2+1):
            for q in [0,1]:
                key='B%dq%d'%(a,q)
                if key not in z:continue
                V=z[key]
                if V.shape[1]==0:continue
                b=Mixed(o,a,q)
                A=mons(n,t-b.b)[0];B=mons(n,b.b)[0]
                items=[]
                for i,j,x in zip(b.i,b.j,V):
                    s=scale(A[i],n)*scale(B[j],n)
                    items.append([list(A[i]),list(B[j]),[ring(u,s*D) for u in np.conj(x)]])
                out['squares'].append([b.mult,items])
    with gzip.GzipFile(name,'wb',compresslevel=6,mtime=0) as f:
        f.write(json.dumps(out,separators=(',',':')).encode())
    report('wrote',name,os.stat(name).st_size)
if __name__=='__main__':
    for n,T in [(9,76960000),(8,79000000)]:
        encode(n,4,T,'bd%d_%d.npz'%(n,T),'bound%d.json.gz'%n)

