"""Affine extended Clifford eigenspaces for two ququints.
Numerical survey; use exact certificates for any claims of lower bounds.
"""
import csv,sys,time
from collections import Counter
from itertools import product
import numpy as np
from scipy import linalg as la, optimize
from math import prod
P=np.arange(625)[:,None]//(5**np.arange(4))%5
def idx(x):
    return x%5@np.array([1,5,25,125])
Y=P[:25,:2]
om=np.exp(2j*np.pi/5)
D=np.zeros((625,25,25),np.complex128)
a=np.arange(25)
D[np.arange(625)[:,None],((Y[None,:,:]+P[:,None,:2])%5)@np.array([1,5]),a[None,:]]=om**(((Y[None,:,:]+3*P[:,None,:2])*P[:,None,2:]).sum(axis=2)%5)
J=np.array([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]])
def classes():
    with open('classes.tsv') as f:
        rows=csv.DictReader(f,delimiter='\t')
        for k,r in enumerate(rows):
            F=P[[int(r['col%d'%j]) for j in range(4)]].T
            sign=int(r['sign'])
            assert np.all((F.T@J@F-sign*J)%5==0)
            H=F.copy();m=1
            while np.any(H!=np.eye(4)):
                H=F@H%5;m+=1
                assert m<200
            assert m==int(r['matrix_order'])
            yield k,F,sign,m,int(r['orbit'])
def unitary(F,sign):
    G=F.copy()
    if sign==-1:G[:,2:]*=-1
    perm=idx(P@G.T)
    H=D[perm[::25]].mean(axis=0)
    x=H[:,np.argmax(la.norm(H,axis=0))];x=x/la.norm(x)
    U=(D[perm[:25]]@x).T.copy()
    assert la.norm(U.conj().T@U-np.eye(25))<1e-11
    for i in [1,5,25,125]:
        d=D[i] if sign==1 else D[i].conj()
        assert la.norm(U@d-D[idx(F@P[i]) ]@U)<1e-11
    return U
def shifts(F):
    R=P-P@F.T
    vals=np.unique(idx(R));filled=set()
    for i,w in enumerate(P):
        if i in filled:continue
        if np.all(F==np.eye(4)) and i>1:break
        q=idx(P[vals]+w)
        filled.update(q)
        yield i,624 if i==1 and np.all(F==np.eye(4)) else len(q)
    assert len(filled)==625 or np.all(F==np.eye(4))
def order(F,m,b):
    t=np.zeros(4,dtype=int)
    for j in range(m):
        t=(F@t+P[b])%5
    return m if not np.any(t) else 5*m
def polar(B,anti):
    if anti:
        U=B.real;V=B.imag
        R=np.block([[U,V],[V,-U]])
        _,w,H=la.svd(R-np.eye(50),check_finite=False)
        A=H[w<1e-7].T
        assert not np.any((w<1e-4)&(w>=1e-7))
        Z=A[:25]+1j*A[25:]
        if Z.shape[1]:
            assert la.norm(B@Z.conj()-Z)<1e-10
            assert la.norm(Z.conj().T@Z-np.eye(Z.shape[1]))<1e-10
            yield 0,Z
    else:
        T,Q=la.schur(B,output='complex',check_finite=False)
        w=np.diag(T)
        assert la.norm(T-np.diag(w))<1e-10
        # Phase convention of U is immaterial. Sort by phase relative to first eigenvalue.
        s=sorted(range(len(w)),key=lambda i:np.round(np.angle(w[i]/w[0])%(2*np.pi),8)%(2*np.pi))
        seen=np.zeros(len(w),bool);n=0
        for i in s:
            if seen[i]:continue
            mask=abs(w-w[i])<1e-7
            assert not np.any(seen&mask)
            seen|=mask
            V=Q[:,mask]
            assert la.norm(B@V-w[i]*V)<1e-10
            yield n,V;n+=1
        assert np.all(seen)
def sectors(verify_table=False):
    coverage={1:0,-1:0}
    for k,F,sign,m,nclass in classes():
        U=unitary(F,sign)
        count=0
        for b,mult in shifts(F):
            C=D[b]@U
            h=order(F,m,b)
            if verify_table:
                W=np.linalg.matrix_power(C if sign==1 else C@C.conj(),h if sign==1 else h//2)
                assert la.norm(W-W[0,0]*np.eye(25))<1e-9
            count+=mult
            for e,V in polar(C,sign==-1):
                r=(V.shape[1]-1)*(1 if sign==-1 else 2)
                yield (k,sign,m,b,h,e,V.shape[1],r,mult*nclass),V,C
        assert count==625
        coverage[sign]+=count*nclass
    assert list(coverage.values())==[5850000000]*2

negidx=(-Y%5)@np.array([1,5])
reps=np.where(a<=negidx)[0]
wt=np.sqrt(1+(reps!=0).astype(float))
ip=((Y[:,None,:]+Y[reps])%5)@np.array([1,5])
im=((Y[:,None,:]-Y[reps])%5)@np.array([1,5])
def central(z):
    return z[ip]*z[im]*wt
def original(z):
    v=(D@z)@z.conj()
    t=np.abs(v)**2
    return np.sum(t*t)/25,np.max(abs(t[1:]-1/26))
def frame(V,anti,rng,center=None):
    n=V.shape[1]
    R=rng.normal(size=(n,n))
    if not anti:R=R+1j*rng.normal(size=(n,n))
    if center is not None:
        r=V.conj().T@center
        R[:,0]=r.real if anti else r
    Q=V@la.qr(R,mode='economic',check_finite=False)[0]
    return Q[:,0],Q[:,1:] if anti else np.column_stack((Q[:,1:],1j*Q[:,1:]))
def state(z0,T,x):
    z=z0+T@x
    return z/la.norm(z)
def residual(z0,T):
    def calc(x,jac=False):
        r=1/np.sqrt(1+x@x)
        z=(z0+T@x)*r
        B=central(z);H=B.T.conj()
        if not jac:
            y=H@B-np.eye(13)/13
            return np.concatenate((y.real.ravel(),y.imag.ravel()))
        Z=r*T.T-r*r*x[:,None]*z
        t=H@((Z[:,ip]*z[im]+Z[:,im]*z[ip])*wt)
        J=t+t.transpose(0,2,1).conj()
        return np.hstack((J.real.reshape(len(x),-1),J.imag.reshape(len(x),-1))).T
    return calc
def run_one(V,anti,rng,center=None,steps=60,audit=False):
    z0,T=frame(V,anti,rng,center)
    f=residual(z0,T);x=np.zeros(T.shape[1])
    if audit and len(x):
        w=rng.normal(size=len(x));g=x+.2*w;h=1e-6
        assert la.norm((f(g+h*w)-f(g-h*w))/(2*h)-f(g,True)@w)<2e-8
        z=state(z0,T,g)
        assert abs(original(z)[0]-1/13-f(g)@f(g))<5e-13
    if len(x)==0:
        v=f(x);return v@v+1/13,z0,0.,1,1
    res=optimize.least_squares(f,x,jac=lambda t:f(t,True),method='lm',max_nfev=steps,
                               gtol=1e-12,ftol=3e-14,xtol=3e-14)
    return 2*res.cost+1/13,state(z0,T,res.x),res.optimality,res.status,res.nfev
def survey(maxdim=12,restarts=3,seed=271204,capture=0):
    start=time.time();rng=np.random.default_rng(seed)
    name='sweep%d'%maxdim+('_capture' if capture==2 else '_replay' if capture else '')
    near={}
    fields='class sign linear_order shift order sector dimension real_parameters elements starts tries P_direct max_flat_error chart_optimality status nfev fixed_error'.split()
    log=open(name+'.tsv','w')
    wr=csv.writer(log,delimiter='\t',lineterminator='\n')
    wr.writerow(fields)
    records={};cnt=Counter();recs=Counter(); vals=Counter()
    best={}; glob=1.;nrun=0
    for data,V,C in sectors(True):
        k,sign,m,b,h,e,n,r,ne=data
        cnt[sign,m,r]+=1
        if r>maxdim: continue
        anti=sign<0
        ns=restarts if r else 1
        results=[run_one(V,anti,rng,audit=(len(records)<3 and j==0)) for j in range(ns)]
        w=min(results,key=lambda t:t[0])
        if r and (w[0]<.081 or w[2]>1e-6):
            z=run_one(V,anti,rng,w[1],steps=120)
            results.append(z)
            if z[0]<w[0]+1e-14:w=z
        nrun+=len(results)
        p,z,stat,ret,it=w;pd,me=original(z)
        fixed=la.norm((C@(z.conj() if anti else z))-z*np.vdot(z,C@(z.conj() if anti else z)))
        assert abs(pd-p)<2e-12 and fixed<1e-10 and abs(la.norm(z)-1)<1e-12
        if pd<.07839999:
            np.save('flag_%d_%d_%d.npy'%(k,b,e),z)
        wr.writerow(list(data)+[ns,len(results),'%.17g'%pd,'%.17g'%me,'%.6g'%stat,ret,it,'%.6g'%fixed])
        if capture and pd<.07840000001:near['k%db%de%d'%(k,b,e)]=z
        key=(sign,h)
        recs[key]+=1
        if key not in best or pd<best[key][0]:
            best[key]=(pd,k,b,e,z)
        if pd<glob:
            glob=pd
            print('new best',data,pd,'flat error',me,'time',time.time()-start,flush=True)
        records[(k,b,e)]=pd
        if len(records)%250==0:
            log.flush()
            print('processed',len(records),'optimizations',nrun,'s',time.time()-start,flush=True)
    log.close()
    print('total',sum(cnt.values()),'within dimension',len(records),'trials',nrun,'min',glob)
    for key in sorted(recs):
        pd,k,b,e,z=best[key];print(key,recs[key],pd,'class,shift,sector',k,b,e)
    np.savez(name+'_best.npz',**{'s%dh%d'%key:row[-1] for key,row in best.items()})
    if capture:np.savez(name+'_near.npz',**near)
    print('runtime',time.time()-start)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='count':
        s=Counter();nr=0;nt=0
        for d,V,C in sectors(True):
            k,sg,m,b,h,e,n,r,v=d
            s[sg,r]+=1;nt+=1
            if r<=12:nr+=1
        print('sectors',nt,'kept',nr,sorted(s.items()))
    else:
        survey(*map(int,sys.argv[1:]))
