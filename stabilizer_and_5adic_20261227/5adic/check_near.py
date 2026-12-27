if not __debug__: raise RuntimeError('run without -O')
"""Independent replay of NEAR.md. All products use integers in Z[omega_5].
Does not import the numerical searcher or any numerical linear algebra library.
"""
from collections import defaultdict
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as F
from math import isqrt,lcm
import gzip,json,sys
V=list(product(range(5),repeat=2))
R=[a for a in V if a<=tuple(-x%5 for x in a)]
def pair(i,j):return (i+24)%48,(j+24)%48
def inv(I):return tuple((i+24)%48 for i in I)
def join(*X):return tuple(sorted(sum(X,())))
def charge(I):
    return tuple(sum((1 if a<24 else -1)*V[1+a%24][j] for a in I)%5 for j in (0,1))
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def sub(a,b):return ((a[0]-b[0])%5,(a[1]-b[1])%5)
def cform(d):
    def f(x,y):return (x**3+x*y*y+d*y**3)%5
    # Determine the frequency from values of the cubic phase at the 25 positions.
    freq={}
    for u in R:
        diff=[(f(x+u[0],y+u[1])+f(x-u[0],y-u[1])-2*f(x,y))%5 for x,y in V]
        k=(diff[5],diff[1])
        assert all(dot(k,x)%5==val for x,val in zip(V,diff))
        freq[u]=k
    assert len(set(freq.values()))==13
    groups=defaultdict(list)
    for u,v in product(R,repeat=2):
        if u==v:continue
        k=sub(freq[u],freq[v]);neg=sub((0,0),k)
        w=(1+int(any(u)))*(1+int(any(v)))
        # Conjugate of first variation, charge -k; keep both orders of the pair.
        L=[(V.index(k)+23,s*dot(k,v)) for s in (-1,1)]
        L+=[(V.index(neg)-1,s*dot(neg,u)) for s in (-1,1)]
        groups[k].append((u,v,w,L))
    src=[]
    # Directly iterate ordered frequency choices at (x+u,x-u,x+v,x-v).
    for n in (1,2,3):
        z=defaultdict(lambda:[0]*5)
        for slots in combinations(range(4),n):
            for tup in product(range(1,25),repeat=n):
                a=[0]*4
                for i,j in zip(slots,tup):a[i]=j
                left,right=sub(V[a[1]],V[a[0]]),sub(V[a[2]],V[a[3]])
                I=tuple(i+23 if p<2 else i-1 for p,i in enumerate(a) if i)
                for u,v,w,L in groups[charge(I)]:
                    shift=dot(left,u)+dot(right,v)
                    for j,b in L:z[join(I,(j,))][(shift+b)%5]+=w
        G={}
        for m,(a,b,c,e,f0) in z.items():
            assert b==f0 and c==e
            if a!=c or b!=c:G[m]=(a-c,b-c)
        src.append(G)
    for Z in src:
        for m,v in Z.items():assert Z.get(tuple(sorted(inv(m))))==v
    return src
def aform():
    p=defaultdict(list)
    # 25 a_h arise by Fourier expansion of the site probabilities; omit frequency 0.
    for i,j in product(range(25),repeat=2):
        if i==j:continue
        I=tuple(([i-1] if i else [])+([j+23] if j else []))
        p[sub(V[i],V[j])].append(I)
    a=[defaultdict(int) for _ in range(3)]
    for k in p:
        for i,j in product(p[k],p[sub((0,0),k)]):a[len(i)+len(j)-2][join(i,j)]+=25
    return a
def gram(blocks):
    seq=defaultdict(list)
    for n in (0,1,2):
        for I in combinations_with_replacement(range(48),n):
            seq[charge(I)].append(I)
    assert len(blocks)==25 and [tuple(z[0]) for z in blocks]==V
    G=defaultdict(int);count=0
    for label,D in blocks:
        mons=seq[tuple(label)]
        assert len(D)==len(mons)==49
        k=len(D[0]);count+=k
        assert 0<k<=49 and all(len(row)==k and all(type(x)==int for x in row) for row in D)
        for a,A in zip(mons,D):
            for b,B in zip(mons,D):
                G[join(inv(a),b)]+=sum(x*y for x,y in zip(A,B))
    return G,count
def reduce_norm(c):
    # Eliminate the first modulus square using ||nu||^2=1.
    for n in (4,3,2):
        for m in [q for q in c if len(q)==n and 0 in q and 24 in q]:
            v=c.pop(m)
            a=list(m);a.remove(0);a.remove(24)
            c[tuple(a)]+=v
            for i in range(1,24):c[join(tuple(a),(i,i+24))]-=v
    assert all(0 not in m or 24 not in m for m in c)
    return c
def bounds(g,h,den):
    # Upper and lower bounds for l1 of the reduced residual.
    X=10**65
    l=isqrt(5*X*X)-X;u=l+1
    lo=hi=0
    for k in g.keys()|h.keys():
        b=g.get(k,0)*2*X;y=h.get(k,0)
        i,j=b+l*y,b+u*y
        hi+=max(abs(i),abs(j))
        if i*j>0:lo+=min(abs(i),abs(j))
    return F(lo,2*X*den),F(hi,2*X*den)
def cert(forms,A,payload,pars,mode,corrupt=0):
    R0,L,J,m,D=pars
    g,h=defaultdict(int),defaultdict(int)
    lin=R0 if mode else R0/2
    quad=R0**2 if mode else F(0)
    scalar=m+F(12,13)*R0**6/(2*J)
    w=[1-(L+J)/2,lin,quad]
    q=[-(1+R0**2)**2/(25*L)*i for i in (1,lin,quad)]
    if corrupt==1:w[1]=-w[1]
    if corrupt==2:scalar+=F(1,10000)
    den=lcm(*[s.denominator*625 for s in w+q+[scalar]],D**2)
    def integer(z):
        assert z.denominator==1
        return z.numerator
    g[()]-=integer(den*scalar)
    for Z,c in zip(forms,w):
        W=integer(c*den/625)
        for k,(a,b) in Z.items():g[k]+=a*W;h[k]+=b*W
    for Z,c in zip(A,q):
        W=integer(c*den/625)
        for k,a in Z.items():g[k]+=a*W
    G=payload
    for k,a in G.items():g[k]-=a*(den//D**2)
    if corrupt==3:g[(1,25)]-=den
    return bounds(reduce_norm(g),reduce_norm(h),den)
def main(tamper):
    def _load_strict(path):
        def _no_dup(pairs):
            d={}
            for k,v in pairs:
                if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
                d[k]=v
            return d
        def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
        def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
        def _no_bool(obj):
            if isinstance(obj,bool): raise ValueError('unexpected JSON bool')
            if isinstance(obj,dict):
                for v in obj.values(): _no_bool(v)
            elif isinstance(obj,list):
                for v in obj: _no_bool(v)
        with gzip.open(path,'rt',encoding='utf-8') as f:
            obj=json.loads(f.read(),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
        _no_bool(obj)
        assert type(obj) is dict and type(obj['den']) is int
        return obj
    p=_load_strict('near90.json.gz')
    R0,L,J,m=[F(p[k]) for k in ('radius','test','tail','margin')]
    D=p['den'];params=R0,L,J,m,D
    assert params==(F(1,3),F(1,2),F(1,10),F(1,125),2**46)
    assert [(d,i) for d,i,_ in p['factors']]==list(product((0,1),repeat=2))
    tol=F(1,10**8)
    A=aform()
    for d in (0,1):
        forms=cform(d)
        print('PASS exact expansion d',d,'term counts',*[len(Z) for Z in forms],flush=True)
        for _,case,bb in p['factors'][2*d:2*d+2]:
            G,count=gram(bb)
            lo,hi=cert(forms,A,G,params,case)
            assert hi<tol,(d,case,hi)
            print('PASS',d,case,'squares',count,'l1 less than',(hi*10**12).__floor__()+1,'* 10^-12',flush=True)
            if tamper:
                for j in [1,2,3]:
                    low,_=cert(forms,A,G,params,case,j)
                    assert low>tol
                print('REJECT cubic sign, shifted constant and extra modulus square')
    base=(1-(L+J)/2)*F(56,625)-(1+R0**2)**2/(25*L)*F(4,25)-F(12,13)*R0**6/(2*J)
    gap=2*L*(m-tol)/(1+R0**2)**4
    assert base>m and gap>F(1,200)
    if tamper:assert gap<F(1,180)
    print('PASS base',base,'normalized growth',gap,'> 1/200')
    print('NEAR90 PASS')
if __name__=='__main__':main('--tamper' in sys.argv)
