"""Real fixed-space degree ten probe. No full complex sphere.
Shear Fourier modes and reflection split GL(2,5)-covariant charge blocks."""
from real_search import *
from scipy import sparse as sp
import ctypes as ct
P=ct.c_void_p;I=ct.c_int
lib=ct.CDLL('./r5map.so')
for name,args,out in [('start',[],P),('stop',[P],None),('count',[P],I),
                      ('fill',[P,I,I,P,P,P],None),('find',[P,I,P,P],None),
                      ('get',[P,I,P,P,P],None)]:
    f=getattr(lib,'r5_'+name);f.argtypes=args;f.restype=out
def ptr(a):return a.ctypes.data
class R5:
    def __init__(self,data,handle,mult):
        self.data=data;self.mult=mult
        M=[r[-1] for r in data];d={m:j for j,m in enumerate(M)};L=len(M)
        def induce(f):
            h=[5*(u%5)+v%5 for u,v in (f(i,j) for i,j in V)]
            return np.array([d[tuple(sorted(h[j] for j in w))] for w in M],np.int32)
        shear=induce(lambda x,y:(x,y+x))
        ref=induce(lambda x,y:(-x,y))
        seq=np.arange(len(M))
        s=np.array([seq,shear,shear[shear],shear[shear[shear]],shear[shear[shear[shear]]]])
        assert np.array_equal(shear[s[4]],seq)
        T=s.min(axis=0);idx=[];seen=set()
        for i in range(len(M)):
            if T[i] in seen:continue
            j=ref[i]
            if T[j]==T[i]:
                v=next(k for k in s[:,i] if ref[k]==k);idx.append(v)
            else:idx.extend([i,j])
            seen.update([T[i],T[j]])
        self.idx=idx=np.array(idx)
        self.shift=s[:,idx];self.size=np.where(shear[idx]==idx,1,5)
        self.reflection=np.array([list(idx).index(ref[k]) for k in idx])
        assert self.size.sum()==L
        m=len(idx)
        A=np.array(M,dtype=np.uint8)
        left=A[idx];right=np.ascontiguousarray(A[self.shift.ravel()])
        dst=np.empty((m,5,m),np.int32)
        lib.r5_fill(handle,m,len(right),ptr(left),ptr(right),ptr(dst))
        self.which=dst
        self.w=np.sqrt(self.size*np.array([data[i][2] for i in idx]))
        say('shear',mult,L,m,'orbits',lib.r5_count(handle))
class Block5:
    def __init__(self,o,mode,weights):
        # mode 0 trivial shear/reflection+, 1 trivial/-; 2 nontrivial, reflection-real
        r=o.reflection;a=np.arange(len(r))
        sel1=np.flatnonzero((a<=r)&((mode!=2)|(o.size==5)))
        sel2=np.flatnonzero((a<r)&((mode!=2)|(o.size==5)))
        if mode==0:sel2=sel2[:0]
        if mode==1:sel1=sel1[:0]
        sel=np.r_[sel1,sel2]
        self.mode=mode;self.o=o;self.sel=sel;self.cut=len(sel1)
        self.d=d=len(sel)
        self.mult=o.mult*(4 if mode==2 else 1)
        p=np.where(sel==r[sel],1,2)
        i,j=np.triu_indices(d);self.tri=i,j
        self.scale=np.where(i==j,1,2)*self.mult
        base=(o.w[sel[i]]*o.w[sel[j]]/5)*np.sqrt(p[i]/p[j])
        sg=np.where(j<len(sel1),1,-1)
        sg1=np.where(i<len(sel1),1,-1)
        ind=[];val=[]
        for h in range(5):
            if mode==2:
                ang=2*np.pi*h/5
                wt=np.where(sg==sg1,np.cos(ang),sg*np.sin(ang))
            else:wt=1.
            for k in (0,1):
                ix=sel[i];jy=sel[j] if k==0 else r[sel[j]]
                y=o.which[ix,h,jy]
                b=wt*base*weights[y]
                if k:b*=np.where(p[j]==2,sg,0)
                ind.append(y);val.append(b)
        self.map=sp.csr_matrix((np.array(val).T.ravel(),np.array(ind).T.ravel(),
             np.arange(0,10*(len(i)+1),10,dtype=np.int32)),shape=(len(i),len(weights)))
        self.map.sum_duplicates();self.map.eliminate_zeros()
        self.buf=np.empty((d,d))
        say('sector',mode,d,'copies',self.mult,'nnz',self.map.nnz)
    def full(self,x):
        i,j=self.tri
        self.buf[i,j]=self.buf[j,i]=self.map@x
        return self.buf
    def back(self,Y,n):
        return self.map.T@(self.scale*Y[self.tri])
    def cone(self,y):
        v,W=la.eigh(self.full(y),driver='evd',check_finite=False,overwrite_a=True)
        self.F=W[:,v>0]*np.sqrt(v[v>0])
        return self.mult*(v[v>0]@v[v>0]),self.back(self.F@self.F.T,len(y))
def prepare5():
    d=coordinates(0,5)
    v=lib.r5_start()
    scans=[R5(d[a],v,k) for a,k in [((0,0),1),((0,1),24)]]
    n=lib.r5_count(v)
    f=np.empty(n,np.int32);m=np.empty(n,np.int32);r=np.empty((n,10),np.uint8)
    lib.r5_get(v,n,ptr(f),ptr(m),ptr(r))
    say('output',n,'total',f.sum())
    wt=1/np.sqrt(f.astype(float)*m)
    P,N=expand(0,5)
    numeric_check(0,5,P,N)
    def contract(C):
        w=np.ascontiguousarray([decode(k) for k in C],np.uint8)
        a=np.empty(len(w),np.int32)
        lib.r5_find(v,len(w),ptr(w),ptr(a))
        assert a.min()>=0
        return wt*np.bincount(a,list(C.values()),minlength=n)
    c=contract(P)/256;I=contract(N)
    lib.r5_stop(v)
    Z=[Block5(o,k,wt) for o in scans for k in (0,1,2)]
    x=np.random.default_rng(223).normal(size=n)
    err=la.norm(sum(b.back(b.full(x),n) for b in Z)-x)
    say('isometry check',err,la.norm(I),la.norm(c))
    assert err<1e-9
    return Z,c,I,r,wt
if __name__=='__main__':
    solve.__globals__['prepare']=lambda sign,t:prepare5()
    solve(0,5,float(sys.argv[1]),int(sys.argv[2]),*sys.argv[3:])

