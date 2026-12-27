"""Integer/Fraction proof for the real and Hermitian matrix rank <=2 sectors.
Checks the full degree-eight polynomial. No numerical code or rank tests."""
from check4 import purity,V,weights
from itertools import combinations,permutations,product
from collections import Counter
from fractions import Fraction as Q
from math import prod,factorial
from flint import fmpz_mat
import json,gzip,sys,time
if not __debug__:raise RuntimeError("use assertions")
start=time.time()
def report(*s):print(round(time.time()-start,3),*s,flush=True)
pr=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
D=2**44
def encode(m):
    assert all(type(j) is int and 0<=j<25 for j in m)
    return prod(pr[j] for j in m)
def decode(k):
    m=[]
    for j,p in enumerate(pr):
        while k%p==0:m.append(j);k//=p
    assert k==1 and len(m)==8
    return m
def parameters(tag):
    assert tag in ['r','h']
    inv=[5*(-x%5)+(-y%5) if tag=='r' else 5*y+x for x,y in V]
    swap=[5*y+x for x,y in V]
    if tag=='r':
        gens=[swap,[5*(2*x%5)+y for x,y in V]]
    else:
        gens=[swap,[5*(2*x%5)+2*y%5 for x,y in V],[5*((x+1)%5)+(y+1)%5 for x,y in V]]
    group={tuple(range(25))};stack=list(group)
    while stack:
        u=stack.pop()
        for f in gens:
            w=tuple(f[i] for i in u)
            if w not in group:stack.append(w);group.add(w)
    assert len(group)==(32 if tag=='r' else 40)
    for g in group:assert sorted(g)==list(range(25)) and all(inv[g[i]]==g[inv[i]] for i in range(25))
    return inv,[[pr[i] for i in g] for g in group]
def solve(tag,L,loss,test):
    inv,group=parameters(tag)
    with gzip.open('realrank_%s_%d.json.gz'%(tag,L),'rt') as f:o=json.load(f)
    assert (o['label'],o['L'],o['D'])==(tag,L,D)
    assert type(o['D']) is type(o['L']) is int
    W=weights([1]*25,4)
    P=purity({x:(i,1) for i,x in enumerate(V)},[1]*25,4)
    code={m:encode(m) for m in W}
    dual={m:encode([inv[i]for i in m]) for m in W}
    def coeff(p):
        A=Counter()
        for (m,n),c in p.items():A[code[m]*dual[n]]+=c
        return A
    Raw=coeff(P);N=coeff({(m,m):w for m,w in W.items()})
    assert sum(N.values())==25**4
    S=Counter();ns=0
    for k,rows in o['squares']:
        assert type(k)is int and k>0
        m,F=zip(*rows);n=len(F[0]);ns+=n
        assert all(len(j)==4 and tuple(j)in W for j in m)
        assert n>0 and all(len(x)==n and all(type(t)is int for t in x) for x in F)
        U=fmpz_mat(list(F))
        A=(U*U.transpose()).tolist()
        u=[code[tuple(j)] for j in m];v=[dual[tuple(j)]for j in m]
        for x,r in zip(u,A):
            for y,c in zip(v,r):
                if c:S[x*y]+=k*int(c)
        report('factor',len(m),n,'weight',k)
    # A sum of all signed 3x3 minors indexed by three positions of each tuple.
    # Repeated rows or columns vanish. This expansion uses raw integer products.
    R=Counter();neg=Counter()
    sg=[(p,(-1)**sum(a>b for i,a in enumerate(p)for b in p[i+1:]))for p in permutations(range(3))]
    ng=0
    for m,c in o['alternants']:
        assert len(m)==8 and type(c)is int
        key=encode(m)
        for I in combinations(range(8),3):
            z=[m[i] for i in I]
            rows=[x//5 for x in z];cols=[x%5 for x in z]
            if len(set(rows))<3 or len(set(cols))<3:continue
            gap=key//prod(pr[x] for x in z)
            ng+=1
            for p,d in sg:
                k=gap*prod(pr[5*rows[i]+cols[p[i]]] for i in range(3))
                R[k]+=c*d
                if d==-1:neg[k]+=c
    report('factors',ns,'alternants',len(o['alternants']),'nontrivial triples',ng)
    # No assumption of zero coefficients at any unvisited admissible index.
    todo=set(R)|set(Raw)|set(S)|set(N)|set(neg)
    M=10**6*D*D;den=Counter();entries=0;orbits=0
    while todo:
        a=next(iter(todo));m=decode(a)
        orbit={prod(g[j] for j in m)for g in group}
        todo.difference_update(orbit)
        w=factorial(8)//prod(factorial(j)for j in Counter(m).values())
        d=len(orbit)*w
        p=sum(Raw[k] for k in orbit);i=sum(N[k] for k in orbit)
        u=sum(S[k] for k in orbit);v=sum(R[k] for k in orbit)
        c=p*M-L*D*D*i-10**6*(u+D*v)
        den[0,d]+=c*c
        if test:
            den[1,d]+=(c-1000*D*D*i)**2
            den[2,d]+=(c+10**6*D*v)**2
            den[3,d]+=(c-2*10**6*D*sum(neg[k] for k in orbit))**2
            den[4,d]+=(c-(M if 2**8 in orbit else 0))**2
        orbits+=1;entries+=len(orbit)
    err=[sum(Q(x,d*M*M) for (j,d),x in den.items() if j==l) for l in range(5 if test else 1)]
    report('entries',entries,'orbits',orbits,'squared residual',err[0])
    assert err[0]<Q(loss,10**6)**2
    report('PASS',tag,'strict P >',Q(L-loss,10**6))
    if test:
        assert all(x>Q(loss,10**6)**2 for x in err[1:])
        report('REJECT higher target, dropped minors, wrong determinant signs, added square')
if __name__=='__main__':solve(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),'--tamper' in sys.argv)
