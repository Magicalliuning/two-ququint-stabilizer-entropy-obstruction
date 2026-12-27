"""Round lifted factors in the raw monomial coordinates for the 9-variable proof."""
from z9refine import *
import json,gzip
def pack(name):
    o,B,v,eps,y=setup(name)
    assert eps==1e-4
    report('residual norm',la.norm(sum(Q.back(Q.F@Q.F.T) for Q in B)-v))
    D=2**50
    out=[]
    for b,q in product((1,2),(0,1)):
        Z=[Q for Q in B if (Q.b,Q.q)==(b,q)]
        Q=Z[0];id1=Q.i;id2=Q.j
        ws=np.array([3]*8+[1],np.int64)
        def weights(d):
            m,_,_,_,_,u=mons(9,d)
            return np.prod(ws[np.array(m)],axis=1)*u
        wt=weights(5-b)[id1]*weights(b)[id2]
        def join(which):
            cols=[]
            for R in Z:
                mul=R.F
                if which=='E':R.F=R.E
                cols.append(R.export())
                R.F=mul
            L=np.column_stack(cols)
            report('block',b,q,which,L.shape,'norm',la.norm(L))
            L=L*(D*np.sqrt(wt))[:,None]
            assert np.max(abs(L))<2**62
            return np.rint(L).astype(np.int64).tolist()
        a=join('A')
        h=join('E') if b==2 else None
        out.append(dict(b=b,q=q,A=a,B=h))
    assert not any(Q.F.shape[1] for Q in B if Q.b==0)
    with gzip.GzipFile('sharp3.json.gz','wb',compresslevel=7,mtime=0) as f:
        f.write(json.dumps(dict(n=9,t=5,den=D,blocks=out),separators=(',',':')).encode())
if __name__=='__main__':pack(sys.argv[1])

