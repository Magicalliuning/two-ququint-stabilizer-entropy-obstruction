"""Exact certificate verifier for real fixed points of an antiunitary involution.
No numerical linear algebra. GL averaging directly from exponent histograms.
A 4-bit count for each of 25 variables suffices since the total degree is 10.
"""
import gzip, json, sys, time
from fractions import Fraction
from itertools import product
from math import factorial,isqrt
from collections import Counter
from flint import fmpz_mat
if not __debug__:raise RuntimeError('assertions required')
start=time.monotonic()
def log(*s):print('%.2f'%(time.monotonic()-start),*s,flush=True)
G=list(product(range(5),repeat=2))
def tag(x,y):return 1<<(4*(5*(x%5)+y%5))
w=[tag(x,y) for x,y in G]
bar=[tag(-x,-y) for x,y in G]
GL=[[tag(a*x+b*y,c*x+d*y) for x,y in G] for a,b,c,d in product(range(5),repeat=4)
    if (a*d-b*c)%5]
assert len(GL)==480
class Orbit(dict):
    def __init__(self):
        super().__init__();self.d=[];self.rep=[]
    def __missing__(self,key):
        exp=[key>>(4*i)&15 for i in range(25)]
        assert sum(exp)==10 and key>>100==0
        h=[j for j,k in enumerate(exp) for _ in range(k)]
        assert sum(j//5 for j in h)%5==sum(j%5 for j in h)%5==0
        m=factorial(10)
        for j in exp:m//=factorial(j)
        u,v,r,s,a,b,c,d,e,f=h
        orb={p[u]+p[v]+p[r]+p[s]+p[a]+p[b]+p[c]+p[d]+p[e]+p[f] for p in GL}
        q=len(self.d)
        assert key in orb and not any(x in self for x in orb)
        self.update(dict.fromkeys(orb,q))
        self.d.append(len(orb)*m);self.rep.append(h)
        return q
def raw(O):
    def pair(h,k,b):
        return [tag(b*(x+h),b*(y+k))+tag(b*(x-h),b*(y-k)) for x,y in G]
    U=[u for u in G if u<=(-u[0]%5,-u[1]%5)]
    A={u:pair(*u,1) for u in U};B={u:pair(*u,-1) for u in U}
    P=Counter()
    for u,v in product(U,repeat=2):
        a=(1+int(any(u)))*(1+int(any(v)))
        t=[i+j for i,j in zip(B[u],A[v])]
        r=[i+j for i,j in zip(B[v],A[u])]
        for i in t:
            for j in r:P[i+j]+=a
    N=Counter(a+b for a,b in zip(w,bar))
    def mult(C):
        R=Counter()
        for a,v in C.items():
            for b,q in N.items():R[a+b]+=v*q
        return R
    K=N
    for _ in range(4):K=mult(K)
    def collapse(C):
        R=Counter()
        for a,b in C.items():R[O[a]]+=b
        return R
    X=collapse(mult(P));Y=collapse(K)
    assert sum(X.values())==sum(Y.values())==25**5
    return X,Y
# sigma = zeta + zeta^-1, sigma^2=1-sigma
trace=[(2,0),(0,1),(-1,-1),(-1,-1),(0,1)]
def calc(O,data):
    A0=Counter();A1=Counter()
    for i,blk in enumerate(data):
        m=blk['mode'];b=blk['mult']
        assert (blk['q'],m)==(1 if i<3 else 24,i%3)
        assert b==blk['q']*(4 if m==2 else 1)
        a=[];c=[[] for j in range(5)];X=[];Y=[]
        for u,x,y in blk['rows']:
            assert len(u)==5 and all(type(v) is int and 0<=v<25 for v in u)
            assert (sum(v//5 for v in u)%5,sum(v for v in u)%5)==(0,int(i>=3))
            assert all(type(v) is int for v in x+y)
            assert len(x)>0 and len(y)==(len(x) if m==2 else 0)
            X.append(x);Y.append(y)
            a.append(sum(w[v] for v in u))
            for h in range(5):
                c[h].append(sum(tag(-(v//5),-v%5-h*(v//5)) for v in u))
        D=fmpz_mat(X)
        U=D*D.transpose()
        if m==2:
            E=fmpz_mat(Y);V=E*E.transpose();W=E*D.transpose();W=W-W.transpose()
            U+=3*V
            V=V.tolist();W=W.tolist()
        U=U.tolist()
        # Collapse the two shear indices by translating both by the first index.
        # Re of w^-h (a + (w-w^-1)b) after GL averaging, multiplied by two.
        for h in range(5):
            r,s=trace[h if m==2 else 0]
            l=trace[1-h][0]-trace[(1+h)%5][0]
            t=trace[1-h][1]-trace[(1+h)%5][1]
            scale=5*b
            if m!=2:
                for key,row in zip(a,U):
                    for j,x in zip(c[h],row):
                        A0[O[key+j]]+=scale*2*x
            else:
                for key,row,col,diag in zip(a,U,V,W):
                    for j,x,y,z in zip(c[h],row,col,diag):
                        k=O[key+j]
                        A0[k]+=scale*(r*x+s*y+l*z)
                        A1[k]+=scale*(r*y+s*(x-y)+t*z)
        log('block',i,'rows',len(a),'factors',len(X[0]),'orbits',len(O.d),'monomials',len(O))
    return A0,A1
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
def run(L,loss,tamper):
    if not __debug__: raise RuntimeError('run without -O')
    with gzip.open('real_%d.json.gz'%L,'rt',encoding='utf-8') as f:C=_load_json_strict(f)
    assert type(C['D']) is int and type(C['L']) is int
    assert C['D']==2**44 and C['L']==L and len(C['blocks'])==6
    O=Orbit();P,N=raw(O)
    log('direct position expansion',len(P),len(N),'orbits')
    X,Y=calc(O,C['blocks'])
    D=2*C['D']**2;M=D*10**9
    H=[Counter() for j in range(3)]
    Q=10**75;lo=isqrt(5*Q*Q)-Q
    assert (lo+Q)**2<5*Q*Q<(lo+Q+1)**2
    for k,d in enumerate(O.d):
        a=(P[k]*10**9-N[k]*L*1000)*D-10**9*int(X[k]);b=-10**9*int(Y[k])
        # Residual = (a+b sigma)/(M*orbit size).
        # Enclose sigma between lo/(2Q) and (lo+1)/(2Q).
        u=2*Q*a+lo*b
        H[0][d]+=max(abs(u),abs(u+b))**2
        H[1][d]+=max(0,abs(u-2*Q*M*N[k]//1000)-abs(b))**2
        H[2][d]+=max(0,abs(u-2*Q*M*int(not any(O.rep[k])))-abs(b))**2
    def err(j):return sum(Fraction(z,d*M*M*4*Q*Q) for d,z in H[j].items())
    log('residual squared upper bound',err(0))
    gap=Fraction(loss,10**9)
    assert err(0)<gap**2 and Fraction(L,10**6)-gap>Fraction(1,13)
    if tamper:
        assert err(1)>gap**2 and err(2)>gap**2
        log('REJECT increased target and extra square (lower errors)')
    log('PASS P >',Fraction(L,10**6)-gap)
if __name__=='__main__':
    a=[int(x) for x in sys.argv[1:] if x.isdigit()]
    run(*(a or (76924,1)),'--tamper' in sys.argv)
