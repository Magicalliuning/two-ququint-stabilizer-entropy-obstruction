"""Integer proof of the sharp order-three bound, invariant n=9 sector.
No solver calls. Uses check_frame3 for integral positions and the separate
Gram spectrum lemma. This file verifies the polynomial, kernel and norm errors.
"""
from check_frame3 import (G,q,w,mul,bar,one,reps,log)
from check3 import coord,S,mon,maps
from check4 import purity
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import lcm
import gzip,json,sys
from flint import fmpz_mat
import numpy as np
if not __debug__:raise RuntimeError('assertions required')
D=2**50
@lru_cache(None)
def monvalue(a):
    if not a:return [one]*144
    return [mul(y,x[a[-1]]) for x,y in zip(reps(),monvalue(a[:-1]))]
def products(indices):
    # Rows of V with normalizing sqrt(weight)/25^5 removed. Q(zeta5) basis 1,z,z^2,z^3.
    cells=[[] for k in range(4)]
    enc=[]
    for a,b in indices:
        L=[mul(x,bar(y)) for x,y in zip(monvalue(a),monvalue(b))]
        for j,row in enumerate(zip(*L)):cells[j].append(list(row))
        enc.append(sum(5*sum(i*i for i in t)-sum(t)**2 for t in L))
    return [fmpz_mat(r) for r in cells],enc
def inner(M,N):
    return sum(int(x)*int(y) for x,y in zip(M.entries(),N.entries(),strict=True))
def galois_norm(M):
    # trace of the squared Frobenius norm, no cancellation with nonreal embeddings
    Z=M[0]+M[1]+M[2]+M[3]
    return 5*sum(inner(T,T) for T in M)-inner(Z,Z)
def galois_gram(M):
    Z=M[0]+M[1]+M[2]+M[3]
    return 5*sum((T*T.transpose() for T in M),fmpz_mat(Z.nrows(),Z.nrows()))-Z*Z.transpose()
def scaling(rows,weight):
    d=lcm(*weight)
    return fmpz_mat([[s*(d//z) for s in y] for z,y in zip(weight,rows,strict=True)]),d
def norm_bound(A,w):
    return sum(Q(sum(x*x for x in row),b*D*D) for b,row in zip(w,A,strict=True))
def check_matrix(data,nrows,ncols):
    assert len(data)==nrows and ncols>0 and all(len(r)==ncols for r in data)
    assert all(type(x) is int for row in data for x in row)
def projector(B,R,H,enc,weight,tamper):
    # B_raw/(sqrt(w) D) is a d by 144 approximation of an orthonormal column basis.
    L,d=scaling(B,weight)
    G=R.transpose()*L
    scale=d*D**2
    Id=fmpz_mat([[scale*int(i==j) for i in range(144)] for j in range(144)])
    defect=G-Id
    delta2=Q(inner(defect,defect),scale**2)
    # E=B^* V. Compute Tr_cyc ||V-BE||_F^2 =
    # Tr_cyc ||V||_F^2 + <B^*B-2I, Tr_cyc EE^*>.
    E=[R.transpose()*h for h in H]
    tr0=sum(a*b for a,b in zip(weight,enc,strict=True))
    Z=galois_gram(E)
    tau2=Q(tr0*scale*D**2+inner(G-2*Id,Z),scale*D**2*25**10)
    assert tau2>=0 and delta2>=0
    log('projector squared defects times 10^20, floors',int(delta2*10**20),int(tau2*10**20))
    assert delta2<Q(1,10**20) and tau2<Q(1,10**20)
    if tamper:
        W=G-2*Id
        assert Q(inner(W,W),scale**2)>1
        # Deleting the B projection leaves the original V norm.
        assert Q(tr0,25**10)>1
        log('REJECT doubled Gram normalization and missing projection')
class Polynomial:
    def __init__(self):
        self.W=S(9,5);self.m=list(self.W);self.d={a:i for i,a in enumerate(self.m)}
        # Fold over H. All nonzero possible entries have equal charge.
        M=self.m;g=len(M)
        h=np.array([sum(q[i] for i in a)%5 for a in M])
        i,j=np.nonzero(h[:,None]==h)
        code=i*g+j
        for R,sw in maps(9,self.W):
            s=np.array([self.d[R[a]] for a in M])
            code=np.minimum(code,(s[j]*g+s[i]) if sw else (s[i]*g+s[j]))
        keys,counts,self.mult=np.unique(code,return_inverse=True,return_counts=True)
        self.c=np.full((g,g),-1,np.int32);self.c[i,j]=counts
        self.den=[int(r)*self.W[M[k//g]]*self.W[M[k%g]] for r,k in zip(self.mult,keys)]
        assert len(keys)==11074 and len(code)==331277
        self.val=[0]*len(keys)
        # 10^4 * (P*N - (49/625+1/10000)*N^5)
        pos={x:(j,1) for x,(j,r) in coord.items()}
        P=purity(pos,w,5)
        for (a,b),v in P.items():
            k=self.c[self.d[a],self.d[b]]
            assert k>=0
            self.val[k]+=10000*D**2*v
        self.target=[0]*len(keys)
        for a,b in self.W.items():
            k=self.c[self.d[a],self.d[a]]
            self.target[k]+=b*D**2
            self.val[k]-=785*b*D**2
    def accumulate(self,indices,mult,A,B):
        # For the pair of mixed monomials (I,J),(K,L), the ordinary entry is (I+L,J+K).
        # Build complete integer Gram blocks in row chunks.
        n=len(indices)
        left=sorted(set(x for x,y in indices));right=sorted(set(y for x,y in indices))
        u={v:k for k,v in enumerate(left)};v={s:k for k,s in enumerate(right)}
        s=np.array([u[a] for a,b in indices],np.int32)
        t=np.array([v[b] for a,b in indices],np.int32)
        j=np.array([[self.d[mon(a,b)] for b in right] for a in left],np.int32)
        k=j[s[:,None],t]
        z=self.c[k,k.T]
        assert np.min(z)>=0 and np.array_equal(z,z.T)
        AT=fmpz_mat(A).transpose()
        BT=None if B is None else fmpz_mat(B).transpose()
        for start in range(0,n,150):
            stop=min(n,start+150)
            G=(fmpz_mat(A[start:stop])*AT)*(-10000)
            if B is not None:G+=fmpz_mat(B[start:stop])*BT
            for j,row in enumerate(G.tolist()):
                i=j+start
                # Real symmetric Gram entries, both orientations map to the same H orbit.
                freq=z[i].tolist()
                self.val[freq[i]]+=mult*int(row[i])
                for l in range(i+1,n):
                    self.val[freq[l]]+=2*mult*int(row[l])
    def residual(self,a):
        V=Counter()
        for x,d in zip(a,self.den,strict=True):V[d]+=x*x
        return sum(Q(x,d*10**8*D**4) for d,x in V.items())
    def finish(self,tamper):
        err=self.residual(self.val)
        log('squared normalized polynomial residual',err)
        assert err<Q(1,10**20)
        if tamper:
            bad=self.residual([a-b for a,b in zip(self.val,self.target)])
            assert bad>Q(1,10**10)
            v=self.val[:];v[self.c[0,0]]-=10**4*D**2*self.W[self.m[0]]
            assert self.residual(v)>Q(1,10**10)
            log('REJECT shifted target and extra square')
def _load_json_strict(fh):
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    return json.load(fh,object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
def verify(tamper=False):
    if not __debug__: raise RuntimeError('run without -O')
    with gzip.open('sharp3.json.gz','rt',encoding='utf-8') as f:doc=_load_json_strict(f)
    assert all(type(doc[k]) is int for k in ('n','t','den'))
    assert (doc['n'],doc['t'],doc['den'])==(9,5,D)
    data=doc['blocks']
    assert all(type(u['b']) is int and type(u['q']) is int for u in data)
    assert [(u['b'],u['q']) for u in data]==[(1,0),(1,1),(2,0),(2,1)]
    terms=Polynomial()
    normA=Q(0);value=Q(0)
    for blk in data:
        b=blk['b'];charge=blk['q'];mult=4 if charge else 1
        L=S(9,5-b);R=S(9,b)
        indices=[(i,j) for i in L for j in R if (sum(q[k] for k in i)-sum(q[k] for k in j))%5==charge]
        weights=[L[i]*R[j] for i,j in indices]
        A=blk['A'];B=blk['B']
        check_matrix(A,len(indices),len(A[0]))
        log('checking',b,charge,len(indices),'squares',len(A[0]))
        normA+=mult*norm_bound(A,weights)
        H,enc=products(indices)
        AT=fmpz_mat(A).transpose()
        X=[AT*M for M in H]
        value+=mult*Q(galois_norm(X),D**2*25**10)
        if b==1:assert B is None
        else:
            check_matrix(B,len(indices),144)
            projector(B,fmpz_mat(B),H,enc,weights,tamper)
        terms.accumulate(indices,mult,A,B)
    log('total trace norm bound',normA)
    log('sum cubic squared evaluations (trace upper)',value)
    assert 0<=normA<400 and 0<=value<Q(1,10**22)
    terms.finish(tamper)
    # Published conservative constants in SHARP3.md
    error=45*(Q(1,10**10)+Q(11,10**14))+20*20*Q(1,10**11)
    assert Q(1,10000*142)-error>Q(1,1500000)
    log('PASS exact sharp bound with gap at least squared distance / 1500000')
if __name__=='__main__':verify('--tamper' in sys.argv)

