"""Explore weighted tangent equations at the five residual sign orbits."""
from f_sign import *
from time import monotonic
start=monotonic()
def report(*x):print(round(monotonic()-start,2),*x,flush=True)
class Basis:
    def __init__(self,n):self.n=n;self.table={}
    def reduce(self,v):
        y={i:int(q)%5 for i,q in v.items() if q%5}
        r={}
        while y:
            i=min(y)
            a=y.pop(i)
            if i not in self.table:
                r[i]=a
                continue
            for j,m in self.table[i].items():
                b=(y.get(j,0)+a*m)%5
                if b:y[j]=b
                else:y.pop(j,None)
        return r
    def push(self,v):
        y={i:int(q)%5 for i,q in v.items() if q%5}
        while y:
            i=min(y)
            a=y.pop(i)
            if i not in self.table:
                b=-pow(a,-1,5)
                self.table[i]={j:x*b%5 for j,x in y.items()}
                return 1
            for j,m in self.table[i].items():
                b=(y.get(j,0)+a*m)%5
                if b:y[j]=b
                else:y.pop(j,None)
        return 0
    def size(self):return self.n-len(self.table)
    def projection(self):
        free=[i for i in range(self.n) if i not in self.table]
        n=len(free);M=np.zeros((self.n,n),np.int32)
        M[free]=np.eye(n,dtype=np.int32)
        for i in sorted(self.table,reverse=True):
            for j,b in self.table[i].items(): M[i]+=b*M[j]
            M[i]%=5
        return M
def compute(s,N=10):
    f=sign(s);Z=polys(4)
    q=Z*f*np.array([1]+[2]*12)
    mat=np.einsum('hk,ik,jk->hij',q,Z,Z).reshape(9,81)%5
    H=[None,np.eye(9,dtype=np.int32).reshape(9,1,9)];dims=[1,9]
    for m in range(2,N+1):
        L=H[-1];d=dims[-1];C=Basis(9*d)
        for i in range(9):
            for j in range(i+1,9):
                for x,y in zip(L[j],L[i]):
                    C.push({**{i*d+k:x[k] for k in x.nonzero()[0]},**{j*d+k:-y[k] for k in y.nonzero()[0]}})
        if m==2:
            for r in mat:C.push(dict(enumerate(r)))
        n=C.size()
        if n==0:break
        u=C.projection().reshape(9,d,n)
        H.append(u);dims.append(n)
        report('dim',s,m,n,'density',np.count_nonzero(u)/u.size)
        if m<4:continue
        # in S_m + w_1..4*S_(m-3) + c*S_(m-4), all linear
        # impose u(x)^4 - 8 u(x) w(x) + 8 f(x) c =0
        pre=dims[m-4];post=dims[m-3]
        a=4*post+pre
        B=Basis(a+n)
        for j in range(13):
            W=np.tensordot(Z[:,j],H[m-3],axes=1).astype(np.int32)%5
            U=W
            for l in range(m-2,m+1):U=U@(np.tensordot(Z[:,j],H[l],axes=1)%5)%5
            X=polys(2)[:,j]
            for i in range(pre):
                v={i:int(8*f[j])}
                for h in range(4):
                    for k in np.nonzero(W[i])[0]:v[pre+h*post+k]=-8*W[i,k]*X[h]
                for k in np.nonzero(U[i])[0]:v[a+k]=U[i,k]
                B.push(v)
        left=[k for k in range(a,a+n) if k not in B.table]
        report('test',m,n,'empty?',len(left),'total vars',a+n,'free',B.size())
        if not left:return m
    return None
if __name__=='__main__':
    import sys
    for i,(s,D,h) in enumerate(cases()):
        if len(sys.argv)>1 and i!=int(sys.argv[1]):continue
        u=compute(s);report('END',s,u)

