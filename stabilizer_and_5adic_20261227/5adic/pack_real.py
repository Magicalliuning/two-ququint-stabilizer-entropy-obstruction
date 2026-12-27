"""Export real fixed-space factors in a sparse cyclotomic representation."""
import gzip,json,sys
from r5search import *
D=2**44
def pack(L):
    B,c,I,r,wt=prepare5()
    z=np.load('real_fixed0_5_%s.npz'%L)
    g=I*(L/1e6)-c
    blocks=[]
    for j,b in enumerate(B):
        F=z['F%d'%j];g+=b.back(F@F.T,len(I))
        o=b.o;r=o.reflection
        m=len(r);d=F.shape[1]
        A=np.zeros((m,d));T=np.zeros_like(A)
        for i,h in enumerate(b.sel):
            p=2 if h!=r[h] else 1
            q=F[i]*(o.w[h]/5/np.sqrt(p))*D
            sign=1 if i<b.cut else -1
            if sign<0 and b.mode==2:
                M=T;q=q/(2*np.sin(2*np.pi/5))
            else:M=A
            M[h]+=q
            if p==2:M[r[h]]+=sign*q
        assert np.max(abs(A))<2**57 and np.max(abs(T))<2**57
        rows=[[list(o.data[o.idx[i]][-1]),np.rint(A[i]).astype(np.int64).tolist(),
               np.rint(T[i]).astype(np.int64).tolist() if b.mode==2 else []] for i in range(m) if np.any(A[i]) or np.any(T[i])]
        blocks.append(dict(q=o.mult,mode=b.mode,mult=b.mult,rows=rows))
        say('pack',j,len(rows),d)
    say('numerical error',la.norm(g))
    with gzip.GzipFile('real_%d.json.gz'%L,'wb',compresslevel=6,mtime=0) as f:
        f.write(json.dumps(dict(D=D,L=L,blocks=blocks),separators=(',',':')).encode())
if __name__=='__main__':pack(int(sys.argv[1]))
