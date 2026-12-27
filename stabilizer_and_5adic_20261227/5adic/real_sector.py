"""Restricted real Clifford fixed spaces. Use passive Fourier coordinates,
so conjugation permutes variables and total frequency splits the SOS Gram.
Generates integer coefficients via real/imaginary pairs."""
from itertools import product,combinations_with_replacement
from math import prod,factorial
from collections import defaultdict,Counter
from functools import lru_cache
primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
V=list(product(range(5),repeat=2))
def plus(x,y,sign=1):return ((x[0]+sign*y[0])%5,(x[1]+sign*y[1])%5)
def neg(x):return (-x[0]%5,-x[1]%5)
def perm(sign4):
    if sign4:return [[i//5*5+(a*i)%5 for i in range(15)] for a in range(1,5)]
    return [[(a*x+b*y)%5*5+(c*x+d*y)%5 for x,y in V]
              for a,b,c,d in product(range(5),repeat=4) if (a*d-b*c)%5]
def bar(j,sign4):
    if sign4:return 5*(j//5)+(-j%5)
    return (-(j//5)%5)*5+(-j)%5
def val(j,sign4):
    if sign4:return (int(j>=10),j%5)
    return V[j]
def vectors(sign4):
    # Numerators for expansion of the physical coordinate amplitudes, denominator two.
    # return (variable,phase i^k,integer)
    if not sign4:return {x:[(i,0,2)] for i,x in enumerate(V)}
    if sign4==3: # real fixed by conjugation and the local reflection
        return {(x,y):([(y,0,2)] if x==0 else [(5+y,0,1),(10+y,0,1 if x in (1,4) else -1)]) for x,y in V}
    return {(x,y):([(y,0,2)] if x==0 else [(5+y,0,1),(10+y,1 if x in (1,4) else 3,1)]) for x,y in V}
def index(j,sign4):return primes[j]
def decode(code):
    k=[]
    for j,p in enumerate(primes):
        while code%p==0:
            k.append(j);code//=p
    assert code==1
    return tuple(k)
def weight(m):
    return factorial(len(m))//prod(factorial(i) for i in Counter(m).values())
def coordinates(sign4,t):
    n=15 if sign4 else 25
    out=defaultdict(list)
    for m in combinations_with_replacement(range(n),t):
        p=sum(val(i,sign4)[0] for i in m)%(2 if sign4 else 5)
        q=sum(i%5 for i in m)%5
        out[p,q].append((prod(primes[i] for i in m),prod(primes[bar(i,sign4)] for i in m),weight(m),m))
    return out
def eqsum(X,Y):
    z=Counter()
    for a,v in X.items():
        if v:
            for b,w in Y.items():
                if w:z[a*b]+=v*w
    return z
def expand(sign4,t):
    R=vectors(sign4)
    def term(x,y,con):
        return [(primes[bar(i,sign4) if con else i]*primes[bar(j,sign4) if con else j],
                 (a+b)*(-1 if con else 1)%4,v*w)
                for i,a,v in R[x] for j,b,w in R[y]]
    rep=[x for x in V if x<=neg(x)]
    W={r:1+(r!=(0,0)) for r in rep}
    B={(x,u,c):term(plus(x,u),plus(x,u,-1),c) for x in V for u in rep for c in (0,1)}
    def C(u,v):
        a,b=Counter(),Counter()
        for x in V:
            for i,j,k in B[x,u,1]:
                for l,m,n in B[x,v,0]:
                    q=(j+m)%4
                    (a if q%2==0 else b)[i*l]+=(-1 if q>=2 else 1)*k*n
        return a,b
    cs={(u,v):C(u,v) for u in rep for v in rep}
    P=Counter()
    for i,u in enumerate(rep):
        for v in rep[i:]:
            a,b=cs[u,v];c,d=cs[v,u]
            H=W[u]*W[v]*(1+(u!=v))
            # Imaginary terms cancel identically by x -> 2x on the active sign4 mode.
            for A,B0,sign in ((a,c,1),(b,d,-1)):
                for x,k in eqsum(A,B0).items():P[x]+=H*sign*k
    N=Counter(primes[j]*primes[bar(j,sign4)] for j in range(15 if sign4 else 25))
    K=Counter({1:1})
    for i in range(t):
        K=eqsum(K,N)
        if i>=4:P=eqsum(P,N)
    return P,K
