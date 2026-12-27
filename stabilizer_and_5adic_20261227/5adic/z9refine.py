"""Correct a nearly optimal Gram factor while staying on the prescribed face."""
from z9face import *
from scipy.sparse.linalg import LinearOperator,cg
def setup(nfile):
    a=np.load(nfile)
    eps=float(a['eps']);y=a['y']
    U=zeros();o,c,B=build(5)
    kernels(o,B,U)
    v=c-(49/625)*o.I
    for Q in B:
        if Q.b==2:v-=eps*Q.back(Q.K@Q.K.T)
        if 'd0' in a:continue
        Y=Q.K.T@Q.full(y)@Q.K
        r,W=la.eigh(Y)
        Q.F=Q.K@(W[:,r>0]*np.sqrt(r[r>0]))
    if 'd0' in a:
        for j,Q in enumerate(B):Q.F=a['d%d'%j]
    return o,B,v,eps,y
def solve_face(nfile,steps=150,cycles=1):
    o,B,v,eps,y=setup(nfile)
    def res():
        return sum(Q.back(Q.F@Q.F.T) for Q in B)-v
    def corr(Q,h):
        Z=Q.full(h)@Q.F
        return Z-Q.E@(Q.E.T@Z)
    def apply(h):
        q=np.zeros(o.d)
        for Q in B:
            if Q.F.shape[1]:
                T=corr(Q,h)@Q.F.T
                q+=Q.back(T+T.T)
        return q
    A=LinearOperator((o.d,o.d),matvec=apply,dtype=np.float64)
    for step in range(cycles):
        g=res();report('initial residual',la.norm(g))
        x=np.zeros_like(g);r=-g;h=r.copy()
        for k in range(steps):
            ah=A@h
            prev=r@r;a=prev/(h@ah)
            x+=a*h;r-=a*ah
            err=la.norm(r)
            if k in (0,1,5) or k%10==9:report('cg',k,err,'solution norm',la.norm(x))
            if err<5e-13:break
            h=r+(r@r/prev)*h
        for Q in B:Q.F+=corr(Q,x)
        report('new error',la.norm(res()))
    np.savez('z9refined_%d.npz'%round(eps*1e8),y=y,eps=eps,**{'d%d'%j:Q.F for j,Q in enumerate(B)})
if __name__=='__main__':solve_face(sys.argv[1],*map(int,sys.argv[2:]))

