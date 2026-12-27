#!/usr/bin/env python3
"""Symmetric ternary reduction with an irreducible positional action.
All 8/12/24-degree fields are represented inside F(3^24). Character
norm fibers on pure modulations determine the physical diagonal.
"""
from itertools import product
from pathlib import Path
from collections import Counter
from math import gcd
from array import array
import argparse
import json
import sys
from local3 import ADD,MUL,NEG,W,ETA,check,field_checks,I
from pole3 import verify

ROOT=Path(__file__).resolve().parent
G=list(product(I,repeat=2))
O=G[0]
U=(1,0)
N=3**12-1
K=5
ZERO=(0,0)
ONE=(1,0)
TWO=(2,0)


def factors(n):
    out=[]
    x=2
    while x*x<=n:
        if n%x==0:
            out.append(x)
            while n%x==0:n//=x
        x+=1
    if n>1:out.append(n)
    return out


def primitive(a,n,power,one):
    return power(a,n)==one and all(power(a,n//p)!=one for p in factors(n))


def fastpow(x,e,mul,one):
    y=one
    while e:
        if e&1:y=mul(y,x)
        x=mul(x,x)
        e//=2
    return y


def mul12(a,b):
    # F81[rho], rho^3=rho+1.
    x,y,z=a%81,(a//81)%81,a//6561
    p,q,r=b%81,(b//81)%81,b//6561
    u=ADD[MUL[y][r]][MUL[z][q]]
    v=MUL[z][r]
    return (ADD[MUL[x][p]][u]+81*ADD[ADD[MUL[x][q]][MUL[y][p]]][ADD[u][v]]
            +6561*ADD[ADD[MUL[x][r]][MUL[z][p]]][ADD[MUL[y][q]][v]])


def add12(a,b):
    return ADD[a%81][b%81]+81*ADD[(a//81)%81][(b//81)%81]+6561*ADD[a//6561][b//6561]


def add(a,b):
    return add12(a[0],b[0]),add12(a[1],b[1])


class Ext:
    def __init__(self):
        field_checks()
        self.g=next(x for x in range(81,10000) if
                    primitive(x,N,lambda t,e:fastpow(t,e,mul12,1),1))
        self.l=L=array("i",[-1])*(N+1)
        self.e=E=array("i")
        a=1
        for i in range(N):
            E.append(a)
            L[a]=i
            a=mul12(a,self.g)
        check(a==1 and min(L[1:])==0 and E[N//2]==2 and L[K]%2==1,"F12 generator")
        E.extend(E[:])
        self.ng=ng=array("i",[0])
        ng.extend(E[L[x]+N//2] for x in range(1,N+1))
        self.c3=c3=array("i",[0])
        c3.extend(E[3*L[x]%N] for x in range(1,N+1))
        check(all(E[L[x]]==x for x in range(1,N+1)),"all logarithms")
        self.roots=[(x,0) for x in W]
        self.ky=L[K]
        check(self.power((0,1),3**12)==(0,2),"quadratic conjugation")
        for j in range(0,N,2329):
            u=(E[j],E[2*j])
            q=self.prod(u,u)
            z=self.square_root(q)
            check(z in (u,self.neg(u)) and self.prod(q,u)==self.cube(u),"extension controls")

    def m(self,x,y):
        return self.e[self.l[x]+self.l[y]] if x and y else 0

    def scale(self,a,v):
        return self.m(a,v[0]),self.m(a,v[1])

    def neg(self,x):
        return self.ng[x[0]],self.ng[x[1]]

    def prod(self,x,y):
        a,b=x
        c,d=y
        m=self.m
        return add12(m(a,c),m(K,m(b,d))),add12(m(a,d),m(b,c))

    def inverse(self,x):
        a,b=x
        m=self.m
        n=add12(m(a,a),self.ng[m(K,m(b,b))])
        check(n,"invertible")
        return self.scale(self.e[N-self.l[n]],(a,self.ng[b]))

    def cube(self,x):
        return self.c3[x[0]],self.m(K,self.c3[x[1]])

    def power(self,x,n):
        return fastpow(x,n,self.prod,ONE)

    def square_root(self,x):
        a,b=x
        if not b:
            if not a:return ZERO
            t=self.l[a]
            if not t%2:return self.e[t//2],0
            return 0,self.e[((t-self.ky)%N)//2]
        m=self.m
        h=add12(m(a,a),self.ng[m(K,m(b,b))])
        if self.l[h]%2:return None
        z=self.e[self.l[h]//2]
        for r in (z,self.ng[z]):
            u=self.ng[add12(a,r)]
            if u and self.l[u]%2==0:
                c=self.e[self.l[u]//2]
                d=self.ng[self.e[N+self.l[b]-self.l[c]]]
                return c,d
        raise RuntimeError("failed square root")


def pos(a,b):
    return (a[0]*b[0]+2*a[1]*b[1])%5,(a[1]*b[0]+a[0]*b[1])%5


def dual(a,v):
    # transpose of multiplication by a^{-1} in F25 with basis (1,sqrt(2)).
    x,y=a
    i=pow(x*x-2*y*y,-1,5)
    return i*(x*v[0]-y*v[1])%5,i*(x*v[1]-2*y*v[0])%5


def plus5(a,b):
    return (a[0]+b[0])%5,(a[1]+b[1])%5


def dot(a,b):
    return (a[0]*b[0]+a[1]*b[1])%5


def orbits(x):
    a=U
    out=[]
    while a not in out:
        out.append(a)
        a=pos(a,x)
    check(a==U,"cycle")
    return out


def orientations(n):
    return [(a,b) for a,b in G[1:] if b in (1,2) and len(orbits((a,b)))==n]


def h_values(B,l):
    if l==24:
        M=N+2
        for i in range(81,10000):
            t=B.prod((i,1),B.inverse((i,2)))
            if primitive(t,M,B.power,ONE):
                break
        else:raise RuntimeError("generator")
        h=B.power((ETA,0),M)
        check(h==TWO and B.power(t,M//2)==(2,0),"long norm class")
        powers=[ONE]
        for j in range(1024):powers.append(B.prod(powers[-1],t))
        large=[ONE]
        for j in range(M//1024+1):large.append(B.prod(large[-1],powers[1024]))
        return M,lambda j:B.scale(ETA,B.prod(powers[j%1024],large[j//1024]))
    if l==8:
        v=[(a,b) for a,b in product(range(81),repeat=2)
           if ADD[MUL[a][a]][NEG[MUL[K][MUL[b][b]]]]==2]
    elif l==6:
        v=[(B.e[(N//(3**6-1))*j],0) for j in range(3**6-1)
           if B.e[(N//(3**6-1))*j*28%N]==2]
    else:
        check(l==3,"small cycle")
        v=[(B.e[(N//26)*j],0) for j in range(26)]
    check(len(v)=={8:82,6:28,3:26}[l],"norm fibers")
    return len(v),v.__getitem__


def physical(B,n,R):
    alpha=next(t for t in G[1:] if len(orbits(t))==24)
    p_orb=orbits(alpha)
    index={t:i for i,t in enumerate(p_orb)}
    q=[U]
    for _ in range(23):q.append(dual(alpha,q[-1]))
    check(len(set(q))==24 and dual(alpha,q[-1])==U,"dual generator")
    s=p_orb.index(R)
    k=q.index(tuple(3*x%5 for x in dual(R,U)))
    l=24//gcd(k,24)
    stride=24//(l if l%2==0 else 2*l)
    power,flip=next((a,b) for a,b in product(range(l),range(2 if l%2 else 1))
                    if (a*k+b*12)%24==stride)
    M,value=h_values(B,l)
    if l==24:
        perm=lambda i:(pow(3,power,M)*i+(M//2)*(power%2))%M
    else:
        lookup={value(i):i for i in range(M)}
        def nextval(x):
            y=B.power(x,3**power)
            return B.scale(2,B.inverse(y)) if flip else y
        t=[lookup[nextval(value(i))] for i in range(M)]
        perm=t.__getitem__
    qvals=M**stride
    lead=qvals//M
    seen=bytearray(qvals)
    reps=[]
    for i in range(qvals):
        if seen[i]:continue
        v=i
        mass=0
        while not seen[v]:
            seen[v]=1
            mass+=1
            a,b=divmod(v,lead)
            v=b*M+perm(a)
        check(v==i and 24%mass==0,"modulation orbits")
        reps.append((i,mass))
    check(all(seen) and sum(t for i,t in reps)==qvals,"total")
    sites=[O]+p_orb[:24//n]
    def partial(start,h):
        z=[ZERO]*len(sites)
        a=h
        i=start
        for _ in range(l):
            v=q[i]
            for j,x in enumerate(sites):
                z[j]=add(z[j],B.scale(W[-dot(v,x)%5],a))
            if l%2:
                t=B.scale(2,B.inverse(a))
                for j,x in enumerate(sites):
                    z[j]=add(z[j],B.scale(W[dot(v,x)],t))
            a=B.cube(a)
            i=(i+k)%24
        check(a==h and i==start,"Frobenius order")
        return z
    small=None if l==24 else [[partial(j,value(i)) for i in range(M)] for j in range(stride)]
    def diagonal(num):
        row=[ONE]*len(sites)
        for j in range(stride):
            num,i=divmod(num,M)
            v=small[stride-1-j][i] if small else partial(0,value(i))
            row=list(map(add,row,v))
        check(row[0] in (ZERO,ONE,TWO),"origin in F3")
        return row
    return l,qvals,reps,diagonal,sites


def grid(B,n,R,sites,roots,sign):
    x={O:roots[0]}
    for p,u in zip(sites[1:],roots[1:]):
        q,v=p,u
        for j in range(n):
            x[q]=v
            q=pos(R,q)
            v=B.cube(v)
            if sign==2:v=B.neg(v)
        check(q==p and v==u,"position covariance")
    check(len(x)==25,"all sites")
    return x


SHIFTS=[[(i,G.index(plus5(s,t))) for i,s in enumerate(G)] for t in G[1:]]


def screen(B,x):
    # H(u,0)^2=2 in a symmetric rank-one chart. The first one is usually enough.
    v=[x[s] for s in G]
    for j,sh in enumerate(SHIFTS):
        s=ZERO
        for i,k in sh:s=add(s,B.prod(v[i],v[k]))
        if B.prod(s,s)!=TWO:return j
    return len(SHIFTS)


def pure_check(B,x):
    for v in G:
        s=t=ZERO
        for u,z in x.items():
            p=B.prod(z,z)
            s=add(s,B.scale(W[dot(v,u)],p))
            t=add(t,B.scale(W[-dot(v,u)%5],p))
        check((s==ONE if v==O else B.prod(s,t)==TWO),"physical modulation")


def remaining(B,x):
    for t in G[1:]:
        for v in G[1:]:
            s=q=ZERO
            for u,a in x.items():
                z=B.prod(a,x[plus5(u,t)])
                s=add(s,B.scale(W[dot(v,u)],z))
                q=add(q,B.scale(W[-dot(v,u)%5],z))
            if B.prod(s,q)!=TWO:return False
    return True


def test(B,n,R,trial,verbose):
    l,qvals,reps,fun,sites=physical(B,n,R)
    hist=Counter()
    ok=0
    totals=0
    bad=[]
    checks=[]
    for idx,(i,mass) in enumerate(reps):
        if trial and idx>=40:break
        p=fun(i)
        r=[B.square_root(x) for x in p]
        if None in r:continue
        if n==8 and any(max(a)>=81 for a in r):continue
        if n==12 and any(a[1] for a in r):continue
        check(all(B.prod(x,x)==v for x,v in zip(r,p)),"pointwise squares")
        ok+=1
        tags=[k for k,v in enumerate(r) if v!=ZERO]
        check(tags,"nonempty")
        for sign in (1,2):
            if B.cube(r[0])!=B.scale(sign,r[0]):continue
            roots=list(r)
            # Every signed orbit factor enters the constant reading only as a
            # sign times its unsigned orbit value. Split into unordered blocks.
            x=grid(B,n,R,sites,roots,sign)
            if ok==1 or ok%709==0:pure_check(B,x)
            rows=[x[s] for s in G]
            groups={O:0}
            for t,z in enumerate(sites[1:]):
                s=z
                for _ in range(n):
                    groups[s]=t+1
                    s=pos(R,s)
            data={}
            for a,b in SHIFTS[0]:
                key=tuple(sorted((groups[G[a]],groups[G[b]])))
                data[key]=add(data.get(key,ZERO),B.prod(rows[a],rows[b]))
            for eps in product((1,2),repeat=len(tags)-1):
                signs=[1]*len(r)
                for k,z in zip(tags[1:],eps):signs[k]=z
                h=ZERO
                for (a,b),v in data.items():
                    h=add(h,v if signs[a]==signs[b] else B.neg(v))
                totals+=1
                if B.prod(h,h)!=TWO:
                    hist[0]+=1
                    continue
                xx={s:(v if signs[groups[s]]==1 else B.neg(v)) for s,v in x.items()}
                j=screen(B,xx)
                check(j>0,"literal sign check")
                hist[j]+=1
                if j==24 and remaining(B,xx):bad.append([i,sign,signs])
        if verbose and ok%5000==0:print("partial",n,R,idx,ok,totals,flush=True,file=sys.stderr)
    return dict(matrix=list(R),cycle=l,parameters=qvals,reps=len(reps),
                orbit_mass=sorted([k,v] for k,v in Counter(a for _,a in reps).items()),
                square=ok,checked=totals,hist=sorted([k,v] for k,v in hist.items()),hits=bad)


def tamper(c):
    raw=json.dumps(c)
    for k in ("duplicate","decimal","bool","nan","mass","matrix","square","hits","omit"):
        q=json.loads(raw)
        if k=="duplicate":bad='{"cases":[],'+raw[1:]
        elif k in ("decimal","bool","nan"):bad='{"extra":'+{"decimal":"1.0","bool":"true","nan":"NaN"}[k]+','+raw[1:]
        else:
            if k=="mass":q["cases"][0]["orbit_mass"][0][1]+=1
            if k=="matrix":q["cases"][0]["matrix"][0]^=1
            if k=="square":q["cases"][0]["square"]+=1
            if k=="hits":q["cases"][0]["hits"].append([0])
            if k=="omit":q["cases"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"mutation")
        try:verify(bad,c)
        except ValueError:print("REJECT",k)
        else:raise RuntimeError(k)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for key in ("generate","tamper","verbose","trial"):cli.add_argument("--"+key,action="store_true")
    cli.add_argument("--degree",type=int,choices=(8,12,24),required=True)
    args=cli.parse_args()
    n=args.degree
    F=Ext()
    items=[]
    for R in orientations(n):
        q=test(F,n,R,args.trial,args.verbose)
        print("case",R,q["cycle"],q["reps"],q["square"],q["checked"],q["hist"],"hits",len(q["hits"]),flush=True)
        items.append(q)
    check(len(items)==(4 if n==24 else 2),"orientation count")
    if not args.trial:
        out=dict(degree=n,generator=F.g,cases=items)
        dest=ROOT/("tame_symmetric_"+str(n)+".json")
        if args.generate:dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
        verify(dest.read_text(),out)
        if args.tamper:tamper(out)
        print("VERIFIED symmetric ternary matrices",n)
