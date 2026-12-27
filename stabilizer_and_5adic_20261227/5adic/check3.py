#!/usr/bin/env python3
"""Independent order-three verifier. Standard library only, exact Python integers.
All polynomials are stored as coefficients of bar(w)^I w^J.
The ring pair (a,b) means a+b*theta, theta^2+theta+1=0.
"""
from itertools import product,combinations_with_replacement
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction
from math import factorial,prod
from copy import deepcopy
import gzip,json,sys
if not __debug__:raise RuntimeError('assertions required')
G=list(product(range(5),repeat=2));O=(0,0)
def times(x,y):
    a,b=x;c,d=y
    return (a*c-b*d)%5,(a*d+b*c-b*d)%5
def add(x,y,s):return ((x[0]+s*y[0])%5,(x[1]+s*y[1])%5)
def pwr(x,n):
    y=(1,0)
    for _ in range(n):y=times(y,x)
    return y
e=(1,2); t=(0,1)
coord={times(pwr(e,j),pwr(t,l)):(j,l) for j in range(8) for l in range(3)}
coord[O]=(8,0)
assert len(coord)==25 and pwr(e,8)==(1,0) and pwr(t,3)==(1,0)
def conj(x):return x[0]-x[1],-x[1]
def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1]
def size2(z):return z[0]**2+z[1]**2-z[0]*z[1]
def term(P,i,j,z,m):
    if z[0] or z[1]:
        a=P[(i,j)]
        a[0]+=m*z[0];a[1]+=m*z[1]
def poly():return defaultdict(lambda:[0,0])
def mon(i,j=()):return tuple(sorted(i+j))
def integer(i):return type(i) is int
def pair(z):return len(z)==2 and all(map(integer,z))
def mono(i,d,n):return len(i)==d and all(integer(j) and 0<=j<n for j in i)
def S(n,d):
    return {u:prod(1 if j==8 else 3 for j in u)*factorial(d)//prod(factorial(b) for b in Counter(u).values()) for u in combinations_with_replacement(range(n),d)}
@lru_cache(None)
def hcoef(n,u,v):
    out=poly()
    for x in G:
        a,b,c,d=(coord[add(x,y,s)] for y in (u,v) for s in (1,-1))
        if max(a[0],b[0],c[0],d[0])>=n:continue
        phase=(c[1]+d[1]-a[1]-b[1])%3 if n==8 else 0
        term(out,mon((a[0],b[0])),mon((c[0],d[0])),[(1,0),(0,1),(-1,-1)][phase],26)
    delta=int(u==v)+int(u==add(O,v,-1))
    if delta:
        for i,m in S(n,2).items():term(out,i,i,(-delta,0),m)
    return list(out.items())
def idealpart(P,n,D,h):
    for u,v,i,j,z in h:
        u,v=tuple(u),tuple(v)
        assert u in coord and v in coord and mono(i,2,n) and mono(j,2,n) and pair(z)
        for (a,b),x in hcoef(n,u,v):
            I=mon(a,tuple(i));J=mon(b,tuple(j));w=mul(z,x)
            term(P,I,J,w,D)
            term(P,J,I,conj(w),D)
def gram(P,n,blocks,sign=-1):
    count=0
    for m,rows in blocks:
        assert integer(m) and m>0
        d=len(rows[0][0]);k=len(rows[0][2]);assert 0<=d<=4 and k>0
        count+=k
        L=[]
        for i,j,z in rows:
            assert mono(i,d,n) and mono(j,4-d,n) and len(z)==k and all(map(pair,z))
            r,s=map(tuple,zip(*z))
            if n==9:assert not any(s)
            L.append((tuple(i),tuple(j),r,s))
        for ii,(i,j,a,b) in enumerate(L):
            for jj in range(ii,len(L)):
                k1,l1,c,d1=L[jj]
                I=mon(i,l1);J=mon(j,k1)
                if n==9:
                    z=sum(u*v for u,v in zip(a,c)),0
                else:
                    x=y=0
                    for u,v,w,t0 in zip(a,b,c,d1):
                        x+=(u-v)*w+v*t0
                        y+=u*t0-v*w
                    z=x,y
                term(P,I,J,z,sign*2*m)
                if ii!=jj:term(P,J,I,conj(z),sign*2*m)
    return count
def maps(n,ms):
    # g^r and Frobenius on F25, combined with complex conjugation
    # iff needed to preserve the chosen eigenspace.
    for r,b in product(range(8),range(2)):
        M={u:tuple(sorted((r+(1+4*b)*j)%8 if j<8 else 8 for j in u)) for u in ms}
        for swap in ((b,) if n==8 else (0,1)):yield M,swap
def average(n,P,ms):
    total=poly();ng=0
    for M,swap in maps(n,ms):
        ng+=1
        for (i,j),z in P.items():
            x,y=(M[j],M[i]) if swap else (M[i],M[j])
            term(total,x,y,z,1)
    return total,ng
def residue(n,D,P,goal=Fraction(1)):
    ms=S(n,4)
    total,ng=average(n,P,ms)
    den=2*ng*D*D*goal.denominator
    groups=Counter()
    for i,w in ms.items():term(total,i,i,(-goal.numerator,0),2*ng*D*D*w)
    for (i,j),z in total.items():
        assert tuple(total.get((j,i),(0,0)))==conj(z)
        groups[ms[i]*ms[j]]+=size2(z)
    R=sum(Fraction(x,m*den*den) for m,x in groups.items())
    assert goal.denominator==1
    return R,ng,len(total)
def check(n,tamper=False):
    with gzip.open('zauner%d.json.gz'%n,'rt') as f:o=json.load(f)
    assert o['n']==n and n in (8,9) and o['D']==2**32
    D=o['D'];P=poly()
    idealpart(P,n,D,o['h'])
    ns=gram(P,n,o['squares'])
    R,ng,cnt=residue(n,D,P)
    print('n',n,'multipliers',len(o['h']),'squares',ns,'averages',ng,'entries',cnt)
    print('exact normalized error squared',R,flush=True)
    assert R<Fraction(1,10000) if n==8 else R<Fraction(1,100)
    if tamper:
        bad=deepcopy(o['h'][:1]);bad[0][4][0]+=D*10**6
        bad2=deepcopy(o['h'][:1]);bad2[0][4]=[-x for x in bad2[0][4]]
        for name in ('multiplier','square','target'):
            Q=deepcopy(P)
            if name=='multiplier':
                idealpart(Q,n,D,bad);idealpart(Q,n,D,bad2)
            if name=='square':
                gram(Q,n,[[1,[[[0]*4,[],[[100*D,0]]]]]])
            E=residue(n,D,Q,Fraction(2 if name=='target' else 1))[0]
            assert E>Fraction(1,100)
            print('REJECTED',name)
    print('PASS',n,flush=True)
if __name__=='__main__':
    for n in (9,8):check(n,'--tamper' in sys.argv)

