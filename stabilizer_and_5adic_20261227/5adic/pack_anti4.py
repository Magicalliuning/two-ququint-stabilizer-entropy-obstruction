"""Round ten-degree SOS of the 15-real-variable anti-order-four sector."""
from real_search import *
import gzip,json
D=2**42
def pack(L):
    d=5
    o,c,I,r,h=prepare(1,d)
    a=np.load('real1_5_%d.npz'%L);y=a['y']
    blocks=[];s=np.zeros_like(y)
    for q in o:
        v,g=q.cone(y);s+=g
        Ls=q.F*(D*q.k)[:,None]
        assert np.max(abs(Ls))<2**62
        blocks.append((q.q,np.rint(Ls).astype(np.int64).tolist()))
    say('error',la.norm(c-I*L/1e6-s))
    with gzip.GzipFile('anti4_%s.json.gz'%L,'wb',compresslevel=7,mtime=0) as f:
        f.write(json.dumps(dict(n=15,t=d,D=D,L=L,blocks=blocks),separators=(',',':')).encode())
if __name__=='__main__':pack(int(sys.argv[1]))

