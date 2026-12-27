"""<worker-node>. Exact integer check after enclosing all Gram coefficients with Acb."""
from flint import arb,acb,acb_mat,ctx,fmpz_mat
from itertools import combinations_with_replacement,product
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import prod,factorial
import sys,gzip,json,time
if not __debug__:raise RuntimeError("assertions required")
ctx.dps=110;ctx.threads=1
D=2**40;G=2**80;start=time.time()
def rep(*a):print(round(time.time()-start,3),*a,flush=True)
def add(x,y,s):return tuple((i+s*j)%5 for i,j in zip(x,y))
def root(n):return acb(0,2*arb.pi()/n).exp()
def vectors(n):
    w=root(5);t=root(3)
    M=acb_mat([[-(w**((i*j+3*i*i)%5))/arb(5).sqrt() for j in range(5)] for i in range(5)])
    I=acb_mat([[int(i==j) for i in range(5)] for j in range(5)])
    A=M.conjugate().transpose()
    assert (M*M).contains(A) and (M*A).contains(I)
    V={}
    for k,s in [(0,0),(1,0),(1,1),(2,0),(2,1)]:
        T=(I+M*(t**((-k)%3))+A*(t**k))*acb(1)/3
        v=[T[i,0] if not s else T[i,1]-T[i,4] for i in range(5)]
        norm=sum(abs(x)**2 for x in v).sqrt()
        assert norm>arb(1)/100
        V[k,s]=[x/norm for x in v]
        z=acb_mat([[x] for x in V[k,s]])
        assert (M*z-z*(t**k)).contains(acb_mat(5,1))
        assert all((V[k,s][i]-(-1)**s*V[k,s][-i]).contains(0) for i in range(5))
    U=acb_mat(list(V.values()))
    assert (U*U.conjugate().transpose()).contains(I)
    # Bases in the two supported character pairs. For n=8 each 2x2 block has rank <=1.
    labels=([(0,0,0)] if n==5 else [])+[(k,a,b) for k in ([1] if n==5 else [1,2]) for a in range(2) for b in range(2)]
    assert len(labels)==n
    return {(i,j):[V[k,a][i]*V[-k%3,b][j] for k,a,b in labels] for i,j in product(range(5),repeat=2)}
def nearest(x):
    y=int((G*x+arb(1)/2).floor().unique_fmpz());assert abs(x*G-y)<1
    return y
def integer_h(n,L2):
    U=vectors(n)
    reps={r:1+int(r!=(0,0)) for r in U if r<=tuple(-x%5 for x in r)}
    def b(r,s):
        a=U[add(s,r,1)];c=U[add(s,r,-1)]
        return [a[i]*c[j]+(a[j]*c[i] if i!=j else 0) for i,j in L2]
    T={r:acb_mat([b(r,s) for s in U]) for r in reps}
    H=[]
    for r,m in reps.items():
        for s,l in reps.items():
            A=(T[r].conjugate().transpose()*T[s]).tolist()
            H.append((m*l,[(nearest(z.real),nearest(z.imag)) for line in A for z in line]))
    assert sum(m for m,z in H)==625
    rep('Gram coefficients enclosed',len(H),len(H[0][1]))
    return H
def verify(n,tamper):
    with gzip.open('pair3_%d.json.gz'%n,'rt') as f:data=json.load(f)
    assert (data['n'],data['L'],data['D'])==(n,78500,D)
    assert all(type(data[k]) is int for k in ('n','L','D'))
    L2=list(combinations_with_replacement(range(n),2))
    L4=list(combinations_with_replacement(range(n),4))
    def quotient(x):
        if n==5:return tuple(sorted(x))
        # In each 2x2 rank-one block the multiset of row and column indices suffices.
        return tuple(sum((a//4,a%4//2,a%2)[0]==k and (a%4//2,a%2)[s]==b for a in x)
                         for k in range(2) for s in range(2) for b in range(2))
    keys={}
    for m in L4:keys.setdefault(quotient(m),len(keys))
    idx={m:keys[quotient(m)] for m in L4}
    d=len(keys);assert d==(70 if n==5 else 259)
    W=[0]*d
    for x in L4:W[idx[x]]+=24//prod(factorial(k) for k in Counter(x).values())
    assert sum(W)==n**4
    H=integer_h(n,L2)
    # Build exact matrices for H_uv times its conjugate. All first indices are barred.
    def mat(j,w=0):return fmpz_mat([[a[j]*(m if w else 1) for a in line] for m,line in H])
    A,B=mat(0).transpose(),mat(1).transpose()
    E,Y=mat(0,1),mat(1,1)
    X=(A*E+B*Y).tolist();Z=(B*E-A*Y).tolist()
    m=len(L2)
    T=[[idx[tuple(sorted(i+j))] for j in L2] for i in L2]
    R=[[0]*d for j in range(d)];J=[[0]*d for j in range(d)]
    for i in range(m*m):
        a,b=divmod(i,m)
        for j in range(m*m):
            c,e=divmod(j,m)
            r,s=T[a][e],T[b][c]
            R[r][s]+=int(X[i][j]);J[r][s]+=int(Z[i][j])
    del X,Z
    rep('exact pure product, quotient',d)
    rtot=0;fac=(G//D)**2
    for rows in data['rows']:
        a,b,w=zip(*rows);nr=len(w[0]);rtot+=nr
        assert nr>0 and all(len(x)==len(a[0]) and len(x)+len(y)==4 and all(type(j)is int and 0<=j<n for j in x+y)for x,y in zip(a,b))
        assert all(len(line)==nr and all(len(z)==2 and all(type(j)is int for j in z) for z in line) for line in w)
        A=fmpz_mat([[v[0] for v in x]for x in w]);B=fmpz_mat([[v[1] for v in x]for x in w])
        X=(A*A.transpose()+B*B.transpose()).tolist()
        Z=(B*A.transpose()-A*B.transpose()).tolist()
        T=[[idx[tuple(sorted(x+y))] for y in b] for x in a]
        for i,j in product(range(len(rows)),repeat=2):
            r,s=T[i][j],T[j][i]
            R[r][s]-=int(X[i][j])*fac;J[r][s]-=int(Z[i][j])*fac
    assert all(R[i][j]==R[j][i] and J[i][j]==-J[j][i]for i,j in product(range(d),repeat=2))
    scale=G*G*10**6
    scores=Counter()
    for i,j in product(range(d),repeat=2):
        diag=(G*G*W[i] if i==j else 0)
        a,b=10**6*R[i][j]-78500*diag,10**6*J[i][j]
        z=W[i]*W[j]
        scores[0,z]+=a*a+b*b
        if tamper:
            scores[1,z]+=(a-1000*diag)**2+b*b
            scores[2,z]+=(a-(scale if i==j==0 else 0))**2+b*b
    def score(q):return sum(F(v,k*scale**2) for (l,k),v in scores.items() if l==q)
    # |h-h_round| <= 2 m^2/G for each of 625 unmerged entries, |h| <= 1.
    eps=F(2*m*m,G);loss=625*(2*eps+eps**2)
    assert loss<F(1,10**12)
    E=score(0)
    rep('n',n,'squares',rtot,'squared residual',E)
    assert E<(F(1,10**6)-loss)**2
    if tamper:
        assert score(1)>F(1,10**6)**2 and score(2)>F(1,10**6)**2
        if n==8:
            assert idx[0,0,0,3]==idx[0,0,1,2] and idx[0,0,0,3]!=idx[0,0,0,2]
        rep('REJECT higher target and extra square')
    rep('PASS strict P > 78499/1000000')
if __name__=='__main__':
    for n in [5,8]:verify(n,'--tamper' in sys.argv)

