"""<worker-node>. Search for a short SOS proof of a full-state neighborhood."""
from neighborhood import assemble,solver,say
import numpy as np
import json,gzip
from fractions import Fraction as F
def export(r,L,J,margin,out):
    data=[]
    D=2**46
    for d in (0,1):
        problem=assemble(d,2)
        for case in (0,1):
            _,z,err=solver(problem,float(r),steps=2600,case=case,L=float(L),J=float(J),margin=float(margin-r**6/(2*J*13)))
            assert err<1e-10,(d,case,err)
            bb=[]
            for (a,b,mon,charge,W) in problem[0]:
                s,U=np.linalg.eigh(z[a:b].reshape(len(mon),-1))
                f=(U*np.sqrt(np.maximum(s,0)))*np.array(W)[:,None]
                U=np.rint(D*f).astype('int64')
                bb.append((charge,U[:,np.any(U!=0,axis=0)].tolist()))
            data.append((d,case,bb))
            say('factor',d,case,err)
    record={'radius':str(r),'test':str(L),'tail':str(J),'margin':str(margin),'den':D,'factors':data}
    with gzip.GzipFile(out,'wb',mtime=0) as g:
        g.write(json.dumps(record,separators=(',',':')).encode())
if __name__=='__main__':
    import sys
    export(*map(F,sys.argv[1:5]),sys.argv[5])
