"""Numerical discovery of a face for the nine-dimensional sharp bound."""
from z9blocks import *
from collections import Counter
def zeros():
    # Candidate minimizers in the fixed order-three sector
    X=[pw(g8,i) for i in range(8)]+[Z]
    def tr(z):return (2*z[0]-z[1])%5
    Q=[norm(x) for x in X]
    ww=np.exp(2j*np.pi/5)
    raw=np.array([[ww**(tr(mul(a,pw(x,3)))) for x in X] for a in G if a!=Z])
    def B(a,b):return (norm(add(a,b))-norm(a)-norm(b))%5
    F=np.array([[sum(ww**B(a,mul(b,pw(T,r))) for r in (range(3) if b!=Z else [0]))/5 for b in X] for a in X])
    raw=np.vstack([raw*ww**((j*np.array(Q))%5) for j in range(5)])
    U=np.vstack((raw,*[(raw@F.T)*ww**((j*np.array(Q))%5) for j in range(5)]))
    U*=np.sqrt(np.array([3]*8+[1]))/5
    assert np.allclose(la.norm(U,axis=1),1)
    R=U@U.conj().T
    assert np.max(abs(R-np.eye(len(R))))<.999
    assert max(abs(pure(z)-49/625) for z in U)<1e-12
    return U
def spectra(U):
    H=U@U.conj().T
    print('shape',H.shape,'coherence',np.max(abs(H-np.eye(len(H)))))
    for b in range(2,7):
        for c in range(1,b//2+1):
            v=la.eigvalsh(H**(b-c)*H.conj()**c)
            print('t,b',b,c,'rank',(v>1e-8).sum(),len(v),'min+',v[v>1e-8][0],'max',v[-1])
    print('distribution row1',Counter(np.round(abs(H[0])**2,9)))
def kernels(o,B,U):
    C={}
    for t in range(o.t+1):
        m,_,_,_,_,w=mons(o.n,t)
        Z=np.prod(U[:,np.array(m,dtype=np.int32)],axis=2)*np.sqrt(w)
        C[t]=Z
    for Q in B:
        p=C[o.t-Q.b][:,Q.i];r=C[Q.b][:,Q.j]
        a=p*r.conj()
        z=sum(s*a[:,Q.V[k]] for k,s in enumerate(Q.sg))*np.sqrt(Q.sizes)/4
        Y=np.concatenate((z.real,z.imag),axis=0)
        v,W=la.eigh(Y.T@Y)
        assert not np.any((v>1e-12)&(v<1e-9))
        Q.K=W[:,v<1e-10];Q.E=W[:,v>1e-10]
        assert la.norm(Y@Q.K)<1e-7
    report('face codim',[Q.E.shape[1] for Q in B])
def basic(t):
    U=zeros();spectra(U);o,c,B=build(t)
    kernels(o,B,U)
    for b in sorted(set(Q.b for Q in B)):
        print('independent',b,sum(Q.mult*Q.E.shape[1] for Q in B if Q.b==b))
def runface(t,eps,m,source=None):
    U=zeros();o,c,B=build(t)
    kernels(o,B,U)
    v=c-(49/625)*o.I
    # reserve a margin on the space orthogonal to the evaluations
    shift=sum(Q.back(Q.K@Q.K.T) for Q in B if Q.b==t//2)
    assert max(abs(shift@o.contract((u:=np.prod(z[np.array(o.m)],axis=1)*np.sqrt(o.M))[o.i]*u[o.j].conj()))
               for z in U[:24])<1e-11
    v-=eps*shift;cnt=0
    def cost(y):
        nonlocal cnt
        cnt+=1
        h=0.;g=-v.copy()
        for Q in B:
            Y=Q.K.T@Q.full(y)@Q.K
            a,w=la.eigh(Y,driver='evd',overwrite_a=True,check_finite=False)
            sel=a>0
            Q.F=Q.K@(w[:,sel]*np.sqrt(a[sel]))
            h+=Q.mult*(a[sel]@a[sel]);g+=Q.back(Q.F@Q.F.T)
        f=.5*h-y@v
        ny=la.norm(y);tr=y@o.I
        if cnt in (1,2,5,10) or cnt%25==0:
            report('iter',cnt,'f',f,'g',la.norm(g),'norm',ny,'tr',tr,
               'ranks',[Q.F.shape[1] for Q in B])
        if ny>1e7:
            report('stopping divergent search',ny)
            raise ArithmeticError('large norm')
        if cnt%250==0:np.savez('warm_face_%s_%s.npz'%(t,round(eps*1e8)),y=y,eps=eps)
        return f,g
    y0=v if source is None else np.load(source)['y']
    try:
        r=opt.minimize(cost,y0,jac=True,method='L-BFGS-B',options=dict(maxiter=m,maxcor=80,gtol=1e-14,ftol=1e-16))
    except ArithmeticError:return
    f,g=cost(r.x)
    report(r.message,cnt,'error',la.norm(g))
    np.savez('face_%s_%s.npz'%(t,round(eps*1e8)),y=r.x,eps=eps,g=g)
if __name__=='__main__':
    if sys.argv[1]=='basic':basic(int(sys.argv[2]))
    else:runface(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),*sys.argv[4:])
