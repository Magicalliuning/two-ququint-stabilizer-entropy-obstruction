"""Convert sparse Macaulay solutions to explicit finite-field monomial multipliers."""
from split3 import *
import json,gzip
out=[]
for p in [11,31,41,61]:
    for n,t in [(8,5),(9,6)]:
        ext=(n==8 and p in (11,41))
        theta=0 if ext else fieldpars(p,n)[1]
        w=fieldpars(p,9)[0]
        A,_,_,(hh,ii,jj,pairs)=build(n,t,p,theta)
        m=mons(n,t-2)[0]
        raw=np.load('split3_%d_%d_%d.npy'%(n,t,p))
        if not ext:raw=np.stack((raw,np.zeros_like(raw)))
        assert raw.shape==(2,A.shape[0])
        rows=[]
        for h,i,j,(a,b) in zip(hh,ii,jj,raw.T):
            if a or b:
                u,v=pairs[h]
                rows.append([u,v,m[i],m[j],int(a),int(b)])
        out.append(dict(p=p,n=n,t=t,w=w,theta=theta,rows=rows))
with gzip.GzipFile('split3.json.gz','wb',compresslevel=7,mtime=0) as f:
    f.write(json.dumps(out,separators=(',',':')).encode())
