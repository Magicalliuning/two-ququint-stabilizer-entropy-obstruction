"""Floating point search in the Schmidt rank <=2 projected invariant space.
Use rank2_data.py to generate integer incidence matrices.
"""
from rank2_data import *
from scipy import linalg as la, optimize as opt

def compressed(depth=2):
    R,K,raw,A,w,o,cm,D=all_data(depth)
    g=gram(A,w,cm,D)
    scale=576 if depth<4 else 1
    v,U=la.eigh(g.astype(float))
    mask=v>1
    T=U[:,mask]/(5*np.sqrt(v[mask]*scale))
    n=T.shape[1]
    # table[Ix,Iy,k] maps normalized invariant coordinate k to a moment
    C=np.ascontiguousarray(T[cm].transpose(2,0,1))
    table=((A.astype(float)@D)@C)@A.T.astype(float)
    report('dim',n,'all values',table.shape,'frobenius',la.norm(25*((table*w)@w*0).reshape(-1)))
    # Check the coordinate metric by direct summation.
    assert la.norm(((table*w)*w[:,None]).reshape(n,-1)@table.reshape(n,-1).T*25-np.eye(n))<1e-9
    return np.ascontiguousarray(table.transpose(1,2,0)).reshape(-1,n),raw,len(K),T
def objectives(table,raw,h):
    z,p,J,q=labels()
    v=np.array([1,-1,1,-1],np.int32)
    xp=(p-3*(p@v)[:,None]*v)%5
    def obj(A):
        x=np.arange(125)
        u=raw[125*x+code(A[:,:3])]
        return 25*table[(u[:,None]*h+u).ravel()].sum(axis=0)
    a=obj(p);c=obj(xp)
    return a,c
@lru_cache(None)
def mons(d):
    L=arr(combinations_with_replacement(range(25),d))
    w=arr(factorial(d)//prod(factorial(t) for t in Counter(x).values()) for x in L)
    label=np.stack((L//5,L%5),axis=2)
    return label,w
def blocks(b):
    a=4-b
    A,u=mons(a);B,w=mons(b)
    S=(A.sum(axis=1)[:,None,:]-B.sum(axis=1))%5
    Q=((A*A).sum(axis=1)[:,None,:]-(B*B).sum(axis=1))%5
    types=[(0,0,5),(0,1,10),(0,2,10)] if b!=2 else [(0,0,1),(0,1,2),(0,2,2),(1,0,20)]
    total=0
    for i,r in enumerate(types):
        for j,t in enumerate(types):
            if i>j:continue
            weight=r[2]*t[2]*(1 if i==j else 2)
            g,f=np.nonzero(((S[:,:,0]==r[0])&(Q[:,:,0]==r[1])) &
                           ((S[:,:,1]==t[0])&(Q[:,:,1]==t[1])))
            total+=weight*len(g)
            yield (b,i,j),weight,A[g],B[f],u[g]*w[f]
    assert total==len(u)*len(w)
def ids(A,B,raw,h):
    def idx(t):
        m,n=A[:,:,t],B[:,:,t]
        mean=4*(m.sum(axis=1)[:,None]+n.sum(axis=1))%5
        # Pairs x=(A,B'), y=(A',B), centered by their common mean.
        C=np.zeros_like(mean)
        for i in range(3):
            v=m[:,i,None] if i<m.shape[1] else n[None,:,i-m.shape[1]]
            C=5*C+(v-mean)%5
        v=raw[125*C+C.T]
        assert v.min()>=0
        return v
    return idx(0)*h+idx(1)
class Block:
    def __init__(self,tag,weight,A,B,w,tab,raw,h):
        self.w=weight; self.d=len(w); self.tag=tag;self.mult=w
        self.I=ids(A,B,raw,h)
        self.data=tab[self.I]*np.sqrt(w[:,None,None]*w[None,:,None])
        self.data=self.data.reshape(self.d**2,-1)
    def full(self,x):
        return (self.data@x).reshape(self.d,self.d)
def setup(depth=2):
    tab,raw,h,T=compressed(depth)
    a,c=objectives(tab,raw,h)
    BB=[]
    for b in [0,1,2]:
        B=[Block(*data,tab,raw,h) for data in blocks(b)]
        for Q in B:
            M=Q.full(a)
            assert la.norm(M-M.T)<1e-10
        assert la.norm(sum(Q.w*(Q.data.T@Q.data) for Q in B)-np.eye(len(a)))<1e-9
        report('blocks',b,[Q.d for Q in B],'minmaxnorm',[(round(la.eigvalsh(Q.full(a))[0],4),round(la.eigvalsh(Q.full(a))[-1],4)) for Q in B])
        BB+=B
    report('trace',a@a,'pure',a@c/(a@a),'coeffnorm',la.norm(c))
    return a,c,BB,T
def cuts(depth=2,steps=100):
    a,c,B,T=setup(depth)
    def newcuts(x,tol=1e-9,maxcount=5):
        mn=0
        for Q in B:
            r,U=la.eigh(Q.full(x),check_finite=False,driver='evd')
            mn=min(mn,r[0])
            dn=0
            for i in range(min(len(r),maxcount)):
                if r[i]>-tol:break
                if i>0 and r[i]<r[i-1]+1e-10:continue
                u=U[:,i];v=np.outer(u,u).ravel()@Q.data
                A.append(v);L.append((Q.tag,u))
                dn+=1
        return mn
    # Coordinates of trace-one moments have norm <= 1.
    A=[];L=[]
    lower=0.
    for i in range(steps):
        r=opt.linprog(c,A_ub=-np.array(A) if A else None,b_ub=np.zeros(len(A)) if A else None,A_eq=[a],b_eq=[1.],bounds=(-1,1),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9,'threads':1})
        if not r.success:
            print(r.message);return
        lower=r.fun
        nz=np.where(r.ineqlin.marginals<-1e-10)[0]
        if len(A)>1000 and i%8==0:
            save=np.where(r.ineqlin.residual<1e-6)[0]
            A=[A[j] for j in save];L=[L[j] for j in save]
        x=r.x
        mn=newcuts(x,1e-11,8)
        if i%4==0 or mn>-1e-8:
            report(i,'lower',lower,'minpiv',mn,'norm',la.norm(x),'ineq',len(A),'active',len(nz))
        if mn>=-1e-9 or lower>.078401:break
    np.savez('rank%d_cuts.npz'%depth,x=x,lower=lower)
    return x
if __name__=='__main__':cuts(int(sys.argv[1]),int(sys.argv[2]))
