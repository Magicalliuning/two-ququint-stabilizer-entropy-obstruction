"""Independent verifier for the commuting real/local-even involutions.
Uses flint just for integer matrix products and complex-ball Sylvester testing.
The input to the certificate is the explicit 15-variable homogeneous polynomial.
"""
from itertools import product,combinations_with_replacement
from collections import Counter
from math import prod,factorial,lcm
from fractions import Fraction as F
from functools import lru_cache
from flint import arb,acb,ctx,fmpz_mat
from check_frame3 import bar,mul,times_int as scale,count,scalar_sum as vsum,one,ldl
import sys,gzip,json
if not __debug__:raise RuntimeError('assertions required')
D=2**50
P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]
V=list(product(range(5),repeat=2))
def neg(i):return i//5*5+(-i)%5
def times(a,b):return tuple(u+v for u,v in zip(a,b,strict=True))
def invsum(x):return tuple(-u for u in x)
def root(i):return count([i%5])
@lru_cache(None)
def basic():
    # All amplitudes are in (1/25)Z[w].
    R=[];sq=count([0,1,1,-1,-1])
    assert mul(sq,sq)==scale(one,5)
    for side,a,e in product(range(2),[1,2],[1,-1]):
        def phase(x,y):return (a*(x*x*y+e*y**3))%5
        for r,s in V[1:]:
            g=lambda i,j:phase(r+i,s+j)-phase(i,j)
            def pol(i,j,k,l):return (g(i+k,j+l)-g(i,j)-g(k,l)+g(0,0))%5
            assert (pol(1,0,1,0)*pol(0,1,0,1)-pol(1,0,0,1)**2)%5
        z={}
        for x,y in V:
            if side:z[x,y]=mul(sq,count([phase(k,y)-k*x for k in range(5)]))
            else:z[x,y]=scale(root(phase(x,y)),5)
        assert all(z[x,y]==z[-x%5,y]==bar(z[x,-y%5]) for x,y in V)
        row=[z[0,y] for y in range(5)]+[times(z[1,y],scale(z[2,y],sg)) for sg in [1,-1] for y in range(5)]
        assert vsum(mul(x,bar(x)) for x in row)==scale(one,625)
        R.append(row)
    return R
def gram(tamper):
    states=[]
    for eps,j in product([1,-1],range(5)):
        for c in basic():
            states.append(tuple(scale(mul(x,root(j*i)),eps if i>=10 else 1) for i,x in enumerate(c)))
    assert len(set(states))==80
    assert all(tuple(a[5*(i//5)+(i*y)%5] for i in range(15)) in states for a in states for y in range(1,5))
    ctx.dps=105
    w=(acb(0,2)*arb.pi()/5).exp()
    pw=[w**i for i in range(4)]
    def value(u):return sum(a*b for a,b in zip(u,pw))/625
    H=[]
    for i,a in enumerate(states):
        row=[]
        for b in states[:i+1]:
            s=vsum(mul(x,bar(y)) for x,y in zip(a,b))
            assert s==bar(s)
            row.append(value(s)**3)
        H.append(row)
    assert ldl(H,1,-arb(1)/4) and ldl(H,-1,arb(3))
    if tamper:
        assert not ldl(H,1,-arb(1)) and not ldl(H,-1,arb(2))
        print('REJECT lower 1 and upper 2')
    print('PASS 80 exact rays, 105 decimal ball Gram3 in (1/4,3)',flush=True)
def basis(x,y,dual):
    j=(-y if dual else y)%5
    if not x%5:return [(P[j],2)]
    return [(P[j+5],1),(P[j+10],1 if x%5 in (1,4) else -1)]
def merge(a,b):
    ret=Counter()
    for p,v in a:
        for q,w in b:ret[p*q]+=v*w
    return [(k,v) for k,v in ret.items() if v]
def build():
    # C is 256 P; T is N^4.
    W=[s for s in V if s<=tuple(-i%5 for i in s)]
    A={(r,s,d):[merge(basis(x+r,y+s,d),basis(x-r,y-s,d)) for x,y in V]
         for r,s in W for d in (0,1)}
    B={}
    for u,v in product(W,repeat=2):
        H=Counter()
        for i,j in zip(A[u+(1,)],A[v+(0,)]):
            for k,a in merge(i,j):H[k]+=a
        B[u,v]=[(k,a) for k,a in H.items() if a]
    C=Counter()
    for u,v in product(W,repeat=2):
        r=(1+int(any(u)))*(1+int(any(v)))
        for k,a in merge(B[u,v],B[v,u]):C[k]+=r*a
    N=[(P[i]*P[neg(i)],1) for i in range(15)]
    T=merge(N,N)
    return Counter({k:v for k,v in C.items() if v!=0}),Counter(dict(merge(T,T)))
def orbit(code):
    m=[];s=1
    for i,p in enumerate(P):
        a=0
        while code%p==0:a+=1;code//=p
        s*=factorial(a);m+=[i]*a
    assert code==1 and len(m)==8 and sum(i>=10 for i in m)%2==sum(m)%5==0
    return {prod(P[i//5*5+i*y%5] for i in m) for y in range(1,5)},factorial(8)//s
def inner(A,B):
    return sum(int(x)*int(y) for x,y in zip(A.entries(),B.entries(),strict=True))
def trgram(V):
    S=sum(V,fmpz_mat(V[0].nrows(),V[0].ncols()))
    return 5*sum((v*v.transpose() for v in V),fmpz_mat(S.nrows(),S.nrows()))-S*S.transpose()
@lru_cache(None)
def row(m):
    if not m:return [one]*8
    return [mul(x,z[m[-1]]) for x,z in zip(row(m[:-1]),basic())]
def block(q,A,B,L,coeff,tamper):
    p,h=q
    ms=[m for m in combinations_with_replacement(range(15),4)
        if sum(i>=10 for i in m)%2==p and sum(m)%5==h]
    size=len(ms)
    w=[24//prod(factorial(t) for t in Counter(m).values()) for m in ms]
    for X,d in [(A,len(A[0])),(B,8)]:
        assert d>0 and len(X)==size and all(len(x)==d and all(type(n) is int for n in x) for x in X)
    a,b=fmpz_mat(A),fmpz_mat(B)
    Z=[fmpz_mat([[s[j] for s in row(m)] for m in ms]) for j in range(4)]
    norm=sum(F(sum(x*x for x in s),D*D*j) for s,j in zip(A,w))
    H=trgram([a.transpose()*v for v in Z])
    trval=F(sum(int(H[i,i]) for i in range(H.nrows())),D*D*25**8)
    mult=1 if h==0 else 4
    den=lcm(*w)
    W=b.transpose()*fmpz_mat([[x*(den//wt) for x in r] for r,wt in zip(B,w)])
    ds=den*D**2
    I=fmpz_mat([[ds*int(i==j) for i in range(8)] for j in range(8)])
    error=F(inner(W-I,W-I),ds**2)
    V=trgram([b.transpose()*v for v in Z])
    tr0=sum(j*sum(5*sum(x*x for x in z)-sum(z)**2 for z in row(m)) for j,m in zip(w,ms))
    tau=F(tr0*ds*D**2+inner(W-2*I,V),ds*D**2*25**8)
    assert 0<=tau<F(1,10**20) and 0<=error<F(1,10**20)
    if tamper:
        assert F(tr0,25**8)>F(1,1000) and inner(W-2*I,W-2*I)>ds**2
        print('REJECT omitted projection and doubled Gram',q)
    R=(a*a.transpose())*10**6-(b*b.transpose())*L
    c=[prod(P[i] for i in m) for m in ms];d=[prod(P[neg(i)] for i in m) for m in ms]
    for i,ar in enumerate(R.tolist()):
        for k,v in zip(d,ar):coeff[c[i]*k]+=mult*int(v)
    print('PASS projector',q,size,a.ncols(),flush=True)
    return mult*norm,mult*trval
def _load_json_strict(fh):
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    def _no_bool(x):
        if isinstance(x, bool): raise ValueError('unexpected JSON bool')
        if isinstance(x, dict):
            for v in x.values(): _no_bool(v)
        elif isinstance(x, list):
            for v in x: _no_bool(v)
    out=json.load(fh,object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
    _no_bool(out)
    return out
def verify(L,tamper):
    if not __debug__: raise RuntimeError('run without -O')
    with gzip.open('klein4_%s.json.gz'%L,'rt',encoding='utf-8') as f:data=_load_json_strict(f)
    assert set(data.keys())=={'D','t','L','blocks'}
    assert all(type(data[k]) is int for k in ('D','t','L'))
    assert (data['D'],data['t'],data['L'])==(D,4,L) and 1<=L<=10000
    assert all(len(item)==3 and len(item[0])==2 and all(type(x) is int for x in item[0]) for item in data['blocks'])
    assert [tuple(q) for q,A,B in data['blocks']]==list(product((0,1),repeat=2))
    gram(tamper)
    C,N=build();G=Counter()
    vals=[block(q,A,B,L,G,tamper) for q,A,B in data['blocks']]
    norm,trval=map(sum,zip(*vals))
    print('factor norm squared, eval bound',norm,trval,flush=True)
    assert 0<=norm<2500 and 0<=trval<F(1,10**22)
    keys=C.keys()|N.keys()|G.keys()
    bins=Counter();ds=10**6*D**2;num=cover=0
    while keys:
        orb,mult=orbit(next(iter(keys)));keys.difference_update(orb)
        assert len({(C[k],N[k]) for k in orb})==1
        num+=1;cover+=len(orb)
        r=sum(C[k]*(ds//256)-(78400+L)*D**2*N[k]-G[k] for k in orb)
        d=mult*len(orb)
        bins[0,d]+=r*r
        bins[1,d]+=(r-1000*D**2*sum(N[k] for k in orb))**2
        bins[2,d]+=(r-(ds if P[0]**8 in orb else 0))**2
    def res(i):return sum(F(a,ds**2*d) for (j,d),a in bins.items() if i==j)
    print('terms/orbits',cover,num,'squared residual',res(0))
    assert res(0)<F(1,10**20)
    if tamper:
        assert res(1)>F(1,10**8) and res(2)>F(1,10**8)
        print('REJECT raised bound and extra square')
    eps=F(L,10**6)
    gap=eps/26-28*(F(1,10**10)+eps*F(1,10**9))-600*F(1,10**11)
    assert gap>eps/30
    print('KLEIN PASS slope at least',eps/30)
if __name__=='__main__':
    L=[int(x) for x in sys.argv[1:] if x.isdigit()]
    verify(L[0] if L else 40,'--tamper' in sys.argv)
