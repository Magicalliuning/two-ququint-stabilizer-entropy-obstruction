"""Integer verifier for the four long unipotent sectors, using Z[w], w^5=1.
No numpy, no SDP and no floating point in this checker.
"""
from itertools import combinations_with_replacement,product
from math import prod,factorial
from collections import Counter,defaultdict
from fractions import Fraction
import sys,json,gzip
if not __debug__:
    raise RuntimeError('assertions required')

V=list(product(range(5),repeat=2))
def xy(x,y,s=1):
    return (x[0]+s*y[0])%5,(x[1]+s*y[1])%5
def poly():
    return defaultdict(lambda:[0]*5)
def mono(*xs):
    return tuple(sorted(sum(xs,())))
def ext(k,c):
    # For c=1 start each orbit at y=0. For c=0 use least (x,y).
    s={};sizes=[]
    for point in ([(x,0) for x in range(5)] if c else V):
        if point in s:continue
        x,y=point;T=[];power=0
        while True:
            T.append(((x,y),power))
            power=(power+5*x*x-5*k-c*c)%25
            x,y=(x+y)%5,(y+c)%5
            if (x,y)==point:break
        if power:
            assert len(T)==1
            continue
        for p,w in T:
            s[p]=len(sizes),w
        sizes.append(len(T))
    assert len(sizes)=={(0,0):5,(1,0):6,(2,0):4,(0,1):5}[k,c]
    return s,sizes
def purity(s):
    out=poly()
    for u,v in product(V,repeat=2):
        h=Counter()
        for x in V:
            points=[xy(x,p,t) for p in (u,v) for t in (1,-1)]
            if not all(p in s for p in points):continue
            a,b,c,d=(s[p] for p in points)
            t=(c[1]+d[1]-a[1]-b[1])%25
            assert t%5==0
            h[mono((a[0],b[0])),mono((c[0],d[0])),t//5]+=1
        for (a,b,t),v1 in h.items():
            for (d,e,r),v2 in h.items():
                out[mono(a,e),mono(b,d)][(t-r)%5]+=v1*v2
    return out
def gram(blocks,n):
    out=poly();squares=0
    for rows in blocks:
        l=len(rows[0][0]);d=len(rows[0][2])
        assert 0<=l<=4 and d>0
        squares+=d
        t=[]
        for a,b,c in rows:
            assert len(a)==l and len(a)+len(b)==4 and len(c)==d
            assert all(type(i) is int and 0<=i<n for i in a+b)
            assert all(len(j)==2 and all(type(i) is int for i in j) for j in c)
            r,s=zip(*c)
            t.append((tuple(a),tuple(b),r,s))
        for i,(a,b,r,s) in enumerate(t):
            for j in range(i,len(t)):
                c,d,p,q=t[j];x=y=z=0
                for r0,s0,p0,q0 in zip(r,s,p,q):
                    x+=r0*p0+s0*q0
                    y+=r0*q0
                    z+=s0*p0
                # conjugate(r+w*s)*(p+w*q)
                I,J=mono(a,d),mono(b,c)
                v=out[I,J];v[0]+=x;v[1]+=y;v[4]+=z
                if j!=i:
                    v=out[J,I];v[0]+=x;v[1]+=z;v[4]+=y
    return out,squares
def normcoef(sizes):
    return {m:prod(sizes[i] for i in m)*factorial(4)//prod(factorial(v) for v in Counter(m).values())
            for m in combinations_with_replacement(range(len(sizes)),4)}
def negative(A,B):
    # Decide A+B sqrt(5)<0, with exact rational inputs.
    if B==0:return A<0
    if B>0:return A<0 and A*A>5*B*B
    return A<=0 or A*A<5*B*B
def verify_one(o):
    k,c,D=o['k'],o['c'],o['D']
    s,sizes=ext(k,c);n=len(sizes)
    assert n==o['n'] and D==2**36
    P=purity(s);G,ns=gram(o['squares'],n)
    W=normcoef(sizes)
    def residue(target):
        E=defaultdict(lambda:[0,0])
        for I in W:
            for J in W:
                v=[1000*(p*D*D-g) for p,g in zip(P[I,J],G[I,J])]
                if I==J:v[0]-=target*D*D*W[I]
                # |v(w)|^2 = s0 + s1*(w+w^-1) + s2*(w^2+w^-2).
                a,b,d=(sum(t*v[(i+h)%5] for i,t in enumerate(v)) for h in (0,1,2))
                Z=E[W[I]*W[J]]
                Z[0]+=2*a-b-d;Z[1]+=b-d
        A,B=(sum(Fraction(v[i],2*m*(1000*D*D)**2) for m,v in E.items()) for i in (0,1))
        assert not negative(A,B)
        return A,B
    A,B=residue(79)
    print('k,c,n',k,c,n,'squares',ns,'monomials',len(W))
    print('squared error A+B*sqrt(5)',A,B,flush=True)
    assert negative(A-Fraction(1,10**10),B)
    if '--tamper' in sys.argv:
        X,Y=residue(80)
        assert not negative(X-Fraction(1,10**10),Y)
        print('REJECT +1/1000 target')
        I=tuple([0]*4)
        G[I,I][0]+=D**2*10000
        X,Y=residue(79)
        assert not negative(X-Fraction(1,10**10),Y)
        print('REJECT added square')
    print('PASS strict P > 7899/100000')
if __name__=='__main__':
    with gzip.open('order5.json.gz','rt') as f: A=json.load(f)
    assert [(a['k'],a['c']) for a in A]==[(0,0),(1,0),(2,0),(0,1)]
    for o in A:verify_one(o)
    print('all long unipotent cases PASS')
