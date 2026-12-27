"""Numerical search for order-three rank-two sector bounds. <worker-node> only."""
from sector_sos import *
import json,gzip
def model(n):
    x=np.arange(5);M=-(np.exp(2j*np.pi/5)**((x[:,None]*x+3*x[:,None]**2)%5))/np.sqrt(5)
    theta=np.exp(2j*np.pi/3);B={};V=[]
    assert la.norm(M@M-M.conj().T)<1e-12
    for k in range(3):
        P=(np.eye(5)+theta**(-k)*M+theta**k*M.conj().T)/3
        for s in (0,1):
            h=P[:,0] if s==0 else P[:,1]-P[:,4]
            if la.norm(h)<1e-7:continue
            B[k,s]=h/la.norm(h);V.append(B[k,s])
    assert set(B)=={(0,0),(1,0),(1,1),(2,0),(2,1)}
    assert la.norm(np.array(V).conj()@np.array(V).T-np.eye(5))<1e-10
    labels=[(k,a,b) for k in ([1,2] if n==8 else [0,1]) for a,b in product(range(2),repeat=2) if k or a+b==0]
    U=np.stack([np.kron(B[-k%3,b],B[k,a]) for k,a,b in labels],axis=1)
    return U,np.array(labels)
def prepare3(n):
    U,label=model(n)
    C=objective(U)
    B=[]
    for b in range(3):
        def energy(d):
            return np.array([sum((label[i] for i in m),np.zeros(3,int)) for m in mons(n,d)[0]])
        vec=((energy(4-b)[:,None]-energy(b))%[3,2,2]).reshape(-1,3)
        e=vec@[4,2,1]
        for i in np.unique(e):B.append(Block(n,4,b,np.nonzero(e==i)[0]))
    assert la.norm(sum(Q.back(Q.apply(C)) for Q in B)-3*C)<1e-7
    say('model',n,'size',len(C),'blocks',[Q.d for Q in B])
    return C,B
def solve(n,L,steps,extra):
    C,B=prepare3(n);M=C-np.eye(len(C))*L/1e6
    terms,w,_=mons(n,4)
    def red(m):
        if n==5:return m
        return tuple(tuple(sorted(2*(j//4)+(j//i)%2 for j in m)) for i in [1,2])
    D0={}
    for m in terms:D0.setdefault(red(m),len(D0))
    v=np.array([D0[red(m)]for m in terms])
    r=np.sqrt(w/np.bincount(v,w)[v])
    u=v[:,None]*len(D0)+v
    rw=r[:,None]*r
    def proj(A):
        a=(rw*A).ravel()
        return rw*(np.bincount(u.ravel(),a.real)+1j*np.bincount(u.ravel(),a.imag))[u]
    M=proj(M)
    say('quotient',len(D0))
    active=np.nonzero(abs(M)>1e-10)
    # Preserve the simultaneous charge sectors, including initially zero entries.
    mask=np.zeros_like(M,dtype=bool)
    for b in B:mask.ravel()[b.idx]=True
    say('dim',mask.sum(),'nonzero',len(active[0]))
    def sym(A):return (A+A.conj().T)/2
    def unpack(y):
        Q=np.zeros_like(C)
        Q[mask]=y.view(np.complex128)
        return proj(sym(Q))
    def cost(x):
        nonlocal cnt
        cnt+=1;Y=unpack(x);g=-M.copy();f=0.
        for b in B:
            r,a=b.negpart(-Y);g+=a;f+=r
        f=f/2-np.vdot(Y,M).real
        if cnt in (1,5,10) or cnt%50==0:say(cnt,f,la.norm(g),la.norm(Y))
        if la.norm(Y)>1e6:raise ArithmeticError("large dual")
        return f,re(proj(sym(g))[mask])
    cnt=0
    r=opt.minimize(cost,re(M[mask]),jac=True,method='L-BFGS-B',options=dict(maxiter=steps,maxcor=50,gtol=1e-13,ftol=1e-15))
    f,g=cost(r.x);say('end',r.message,la.norm(g))
    def apply(x):
        z=np.zeros_like(C)
        for b in B:
            v=(b.apply(x)@b.F)@b.F.conj().T
            z+=b.back(v+v.conj().T)
        return proj(sym(z))
    def res():return proj(sym(sum(b.back(b.F@b.F.conj().T) for b in B)-M))
    for j in range(3):
        g=res()
        if la.norm(g)<1e-8:break
        x=np.zeros_like(C);v=-g;h=v.copy();best=la.norm(v),x.copy()
        for a in range(extra):
            t=apply(h);s0=np.vdot(v,v).real;step=s0/np.vdot(t,h).real
            x+=step*h;v-=step*t
            if la.norm(v)<best[0]:best=la.norm(v),x.copy()
            if best[0]<1e-9:break
            h=v+(np.vdot(v,v).real/s0)*h
        x=best[1];d=[b.apply(x)@b.F for b in B]
        A=apply(x);E=proj(sym(sum(b.back(k@k.conj().T) for b,k in zip(B,d))))
        s1=1.
        while la.norm(g+s1*A+s1*s1*E)>=la.norm(g) and s1>1e-8:s1/=2
        for b,k in zip(B,d):b.F+=s1*k
        say('cg',j,best[0],s1,la.norm(res()))
    D=2**40;rows=[]
    for b in B:
        if b.F.shape[1]==0:continue
        X,a,_=mons(n,4-b.b);Y,c,_=mons(n,b.b)
        # convention Gram F F*, powers bar(x) x. Store F, not conjugated.
        rows.append([[X[i],Y[j],[[int(round(z.real)),int(round(z.imag))]for z in f*(D*np.sqrt(a[i]*c[j]))]]for i,j,f in zip(b.i,b.j,b.F)])
    with gzip.GzipFile('pair3_%d.json.gz'%n,'wb',mtime=0) as h:h.write(json.dumps(dict(n=n,D=D,L=L,rows=rows),separators=(',',':')).encode())
if __name__=='__main__':solve(*map(int,sys.argv[1:5]))
