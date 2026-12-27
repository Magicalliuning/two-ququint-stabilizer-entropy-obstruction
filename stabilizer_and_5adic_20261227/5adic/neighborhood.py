"""Local polynomial projection onto the first variation of the double-copy Gram.
Search use only; adjacency of monomials, charge decomposition and numerical solver.
"""
import numpy as np
import time,sys
from itertools import product,combinations_with_replacement
from collections import defaultdict
from check_local import freq,h,V,R
import scipy.linalg as la
start=time.time()
def say(*s):print(round(time.time()-start,2),*s,flush=True)
def conj(x):return tuple((i+24)%48 for i in x)
def charge(x):
    return tuple(sum((1 if i<24 else -1)*V[1+i%24][a] for i in x)%5 for a in range(2))
def munion(*args):return tuple(sorted(sum(args,())))
def exact(d):
    # integers times 1/625 in the basis 1,2cos(2pi/5).
    K,T,Q=[defaultdict(lambda:[0,0]) for _ in range(3)]
    def add(D,ix,w,p,q):
        c=D[ix];c[0]+=w*(p[0]*q[0]+p[1]*q[1]);c[1]+=w*(p[0]*q[1]+p[1]*q[0]-p[1]*q[1])
    col={u:freq(u,d) for u in R}
    buckets=defaultdict(list)
    for u,v in product(R,repeat=2):
        if u==v:continue
        k=tuple((a-b)%5 for a,b in zip(col[u],col[v]))
        l=tuple(-a%5 for a in k)
        buckets[k].append((u,v,(1+int(any(u)))*(1+int(any(v))),[(24+V.index(k)-1,h(k,v)),(V.index(l)-1,h(k,u))]))
    for n,table in ((1,K),(2,T),(3,Q)):
        for i in range(max(0,n-2),min(n,2)+1):
            for a in combinations_with_replacement(range(24,48),i):
                for b in combinations_with_replacement(range(24),n-i):
                    m=munion(a,b)
                    def pol(seq,u):
                        if not seq or len(seq)==2 and seq[0]==seq[1]:return (1,0)
                        j=V[1+seq[0]%24];k=V[1+seq[1]%24] if len(seq)==2 else (0,0)
                        return h((j[0]-k[0],j[1]-k[1]),u)
                    for u,v,w,L in buckets[charge(m)]:
                        p,q=pol(a,u),pol(b,v)
                        y=(p[0]*q[0]+p[1]*q[1],p[0]*q[1]+p[1]*q[0]-p[1]*q[1])
                        for j,z in L:
                            add(table,munion(m,(j,)),w,y,z)
    return K,T,Q
def assemble(d,version=1):
    K,T,Q=exact(d)
    say('exact',d,len(K),len(T),len(Q))
    by=defaultdict(list)
    for m in [()]+[(i,) for i in range(48)]+list(combinations_with_replacement(range(48),2)):
        by[charge(m)].append(m)
    keys={};blocks=[];end=0
    idlist=[];weights=[]
    def idx(m):
        if m not in keys:keys[m]=len(keys)
        return keys[m]
    for label in V:
        L=by[label]
        n=len(L)
        # Weights chosen so each degree part has approximately unit norm.
        W=[(1 if not m else 2**-.5 if len(m)==1 or m[0]!=m[1] else .5) for m in L]
        blocks.append((end,end+n*n,L,label,W))
        end+=n*n
        for i,x in enumerate(L):
            for j,y in enumerate(L):
                idlist.append(idx(munion(conj(x),y)));weights.append(W[i]*W[j])
    ids=np.array(idlist)
    weights=np.array(weights)
    norms=np.sqrt(np.bincount(ids,weights*weights))
    scale=weights/norms[ids]
    tar=np.zeros((7 if version==2 else 4,len(keys)))
    for j,D in enumerate((K,T,Q)):
        for k,(a,b) in D.items():tar[j,idx(k)]=(a+b*(5**.5-1)/2)/625
    for i in range(24):tar[3,idx((i,i+24))]=1
    if version==2:
        for j,D in enumerate(avec()):
            for k,v in D.items():tar[4+j,idx(k)]=v/625
    assert len(norms)==len(keys)
    # Sphere ideal, all charge-zero degree-0,2 polynomials.
    S=np.zeros((len(keys),len(by[(0,0)])))
    for j,m in enumerate(by[(0,0)]):
        S[idx(m),j]+=1
        for i in range(24):S[idx(munion(m,(i,i+24))),j]-=1
    S/=norms[:,None]
    nz=np.flatnonzero(np.any(S!=0,axis=1))
    B=la.orth(S[nz,:])
    def proj(v):
        w=v.copy();w[nz]-=B@(B.T@w[nz]);return w
    def direct(x):return proj(np.bincount(ids,x*scale))
    def adj(y):return scale*proj(y)[ids]
    batches=[]
    for n in {len(k[2]) for k in blocks}:
        g=[(x[0],x[1]) for x in blocks if len(x[2])==n]
        a=np.concatenate([np.arange(x,y) for x,y in g])
        batches.append((a,n))
    def cone(x):
        ans=np.empty_like(x)
        for a,n in batches:
            X=x[a].reshape(-1,n,n)
            s,U=np.linalg.eigh(X)
            ans[a]=((U*np.maximum(s,0)[:,None,:])@U.transpose(0,2,1)).ravel()
        return ans
    say('compiled',len(keys),len(ids),B.shape)
    return blocks,direct,adj,cone,tar,norms,proj
def target(tar,r,L=0.3,margin=0.002,case=1):
    K,T,Q,N=tar
    a=r**3+.283*(1+r*r)*(.4+.98*r)+margin
    return (1-L)*K-(a*a/(4*L))*N+((r*T+r*r*Q) if case else r*T*.5)
def solver(problem,r,steps=180,case=1,L=.3,margin=.002,x0=None,save=None,J=.1):
    blocks,direct,adj,cone,tar,norms,proj=problem
    y=proj((target(tar,r,L,margin,case) if len(tar)==4 else target2(tar,r,L,margin,case,J))/norms)
    s=adj(y)
    x=s.copy() if x0 is None else x0
    say('target',r,case,L,margin,'norms',la.norm(s))
    for i in range(steps+1):
        z=cone(x)
        g=y-direct(z)
        err=la.norm(g)
        if i in (0,1,3,5,10,20,50,100) or i%200==0 or i==steps or err<1e-12:
            say('step',i,'err',err,'x',la.norm(x),'z',la.norm(z),'d',la.norm(z-x), 'diag',np.max(z))
        if err<1e-12:break
        x=z+adj(y-direct(2*z-x))
    if save:np.savez(save,x=x,z=z,y=y)
    return x,z,err
if __name__=='__main__':
    d=int(sys.argv[1]);p=assemble(d)
    for q in sys.argv[2:]:
        r=float(q);solver(p,r,steps=240,save='near%d_%s.npz'%(d,q))

def avec():
    # 625 times the coefficient pieces of the squared probability residual.
    d=defaultdict(list)
    for i in range(48):
        d[charge((i,))].append((i,))
    for i in range(24):
        for j in range(24,48):
            if i!=j-24:d[charge((i,j))].append((i,j))
    G=[defaultdict(int) for i in range(3)]
    for L in d.values():
        for x,y in product(L,repeat=2):
            G[len(x)+len(y)-2][munion(conj(x),y)]+=25
    return G
def target2(tar,r,L=.4,margin=.0001,case=1,J=.1):
    K,T,Q,N,A,B,C=tar
    q=1 if case else .5
    s=1 if case else 0
    return (1-(L+J)/2)*K-(margin+r**6/(2*J))*N+r*q*T+r*r*s*Q-((1+r*r)**2/(25*L))*(A+r*q*B+r*r*s*C)
