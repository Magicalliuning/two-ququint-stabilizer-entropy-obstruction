#!/usr/bin/env python3
"""Frobenius spectra on all 156 points, 156 Lagrangians and 936 flags.
Coordinates are (u1,u2,v1,v2). No matrix data are used as input.
"""
import argparse
import json
from pathlib import Path
from itertools import product
from collections import Counter
from functools import lru_cache

ROOT=Path(__file__).resolve().parent
F=range(5)
J=range(2)
M=tuple(product(F,repeat=4))
Z=(0,)*4
I=(1,0,0,1)
ID=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))


def check(p,msg):
    if not p:raise ValueError(msg)


def mul(a,b):
    return tuple((a[2*i]*b[j]+a[2*i+1]*b[j+2])%5 for i,j in product(J,repeat=2))


def scale(c,a):
    return tuple(c*x%5 for x in a)


def tr(a):
    return a[0],a[2],a[1],a[3]


def det(a):
    return (a[0]*a[3]-a[1]*a[2])%5


def dual(a):
    return scale(pow(det(a),-1,5),(a[3],-a[2],-a[1],a[0]))


def blocks(a,b,c,d):
    return tuple(q[i:i+2]+r[i:i+2] for q,r in ((a,b),(c,d)) for i in (0,2))


def orth(a,b):
    return blocks(*((x,0,0,y) for x,y in zip(a,b)))


def mat(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(p,q))%5 for q in zip(*b)) for p in a)


def action(a,p):
    return tuple(sum(t*v for t,v in zip(r,p))%5 for r in a)


def powerorder(a):
    x=ID
    for k in range(1,121):
        x=mat(a,x)
        if x==ID:return k
    raise ValueError("unexpected order")


def symp(p,q):
    return (p[2]*q[0]+p[3]*q[1]-p[0]*q[2]-p[1]*q[3])%5


def canonical(p):
    return scale(pow(next(u for u in p if u),-1,5),p)


@lru_cache(None)
def space():
    lines=sorted({canonical(p) for p in M if p!=Z})
    planes=set()
    for i,p in enumerate(lines):
        for q in lines[:i]:
            if symp(p,q):continue
            r=[p]+[canonical(tuple((x+c*y)%5 for x,y in zip(q,p))) for c in F]
            check(len(set(r))==6,"independent span")
            planes.add(tuple(sorted(r)))
    planes=sorted(planes)
    flags=[(x,h) for h in planes for x in h]
    check([len(lines),len(planes),len(flags)]==[156,156,936],"building sizes")
    check(all(v==6 for v in Counter(x for x,h in flags).values()),"incidences")
    return lines,planes,flags


def cycles(seq,fun):
    rem=set(seq)
    stats=Counter()
    fixed=0
    for p in seq:
        if p not in rem:continue
        x=p
        n=0
        while x in rem:
            rem.remove(x)
            n+=1
            x=fun(x)
        check(x==p,"permutation")
        stats[n]+=1
    check(not rem and sum(k*v for k,v in stats.items())==len(seq),"mass")
    return tuple(sorted(stats.items()))


def evaluate(a,m):
    check(all(symp(action(a,p),action(a,q))==m*symp(p,q)%5 for p,q in product(ID,repeat=2)),
          "multiplier")
    lines,planes,flags=space()
    lp={x:canonical(action(a,x)) for x in lines}
    hp={h:tuple(sorted(lp[x] for x in h)) for h in planes}
    n=powerorder(a)
    check(n in (8,12,24,40,104,120),"linear order")
    row=(cycles(lines,lp.__getitem__),cycles(planes,hp.__getitem__),
         cycles(flags,lambda x:(lp[x[0]],hp[x[1]])))
    check(all(n%k==0 for r in row for k,v in r),"period divides order")
    check(all(20*k%n==0 and k>1 for k,v in row[2]),"flag obstruction")
    return n,row


def matrices(m):
    def irr(a):
        return (a[1]*a[1]-4*a[0])%5 in (2,3)
    def companion(p):
        d,t=p
        return (0,-d%5,1,t)
    pol=[(d,t) for d in (1,2,3,4) for t in F]
    split=[(m,t) for t in F]
    for p in split:
        for q in split:
            if not irr(p) and not irr(q):continue
            yield "planes",orth(companion(p),companion(q))
    for p in pol:
        if not irr(p):continue
        a=companion(p)
        d=scale(m,dual(a))
        yield "dual",blocks(a,Z,Z,d)
        for x,y,z in product(F,repeat=3):
            h=(x,y,y,z)
            if not det(h):continue
            if mul(mul(tr(a),h),a)!=scale(m,h):continue
            yield "jordan",blocks(a,Z,mul(d,h),d)
    # In F25[r]/(r^2-k), k=2+sqrt(2) has norm 2 and is a nonsquare.
    # Multiplication by p+r*q in the two F25 coordinates. Solve
    # norm to F25 = p^2-k*q^2 = m. The two coordinates are dual
    # via Tr(x*y)/2, whose Gram matrix is diag(1,2).
    def mult(t):
        x,y=t
        return (x,2*y%5,y,x)
    k=mult((2,1))
    l=(1,0,0,2)
    r=(1,0,0,3)
    cnt=0
    for x,y,z,w in M:
        p,q=mult((x,y)),mult((z,w))
        u=mul(p,p)
        v=mul(k,mul(q,q))
        if tuple((a-b)%5 for a,b in zip(u,v))!=scale(m,I):continue
        if not any(q):continue
        a=blocks(p,mul(k,mul(q,r)),mul(l,q),mul(l,mul(p,r)))
        check(powerorder(a)==104,"quartic order")
        cnt+=1
        yield "quartic",a
    check(cnt==24,"quartic count")


def compute():
    raw=[]
    counts=Counter()
    for m in (2,3):
        for kind,a in matrices(m):
            n,row=evaluate(a,m)
            raw.append((m,kind,a,n,row))
            counts[n,row]+=1
    summary=sorted(counts)
    index={t:i for i,t in enumerate(summary)}
    out=dict(spectra=[[n,q,counts[n,q]] for n,q in summary],
             entries=[[m,kind,a,index[n,q]] for m,kind,a,n,q in raw])
    return json.loads(json.dumps(out))


def verify(src,result):
    def fail(x):raise ValueError("noninteger")
    def pairs(x):
        check(len(dict(x))==len(x),"duplicate")
        return dict(x)
    a=json.loads(src,object_pairs_hook=pairs,parse_float=fail,parse_constant=fail)
    check(json.dumps(a,sort_keys=True)==json.dumps(result,sort_keys=True),"certificate mismatch")


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","bool","cycles","weight","omit","matrix","type"):
        a=json.loads(raw)
        if key=="duplicate":b='{"entries":[],'+raw[1:]
        elif key in ("decimal","nan","bool"):b='{"x":'+{"decimal":"1.0","nan":"NaN","bool":"true"}[key]+','+raw[1:]
        else:
            if key=="cycles":a["spectra"][0][1][0][0][0]+=1
            if key=="weight":a["spectra"][0][2]+=1
            if key=="omit":a["entries"].pop()
            if key=="matrix":a["entries"][0][2][0][0]^=1
            if key=="type":a["entries"][0][3]^=1
            b=json.dumps(a)
        try:verify(b,c)
        except ValueError:print("REJECT",key)
        else:raise ValueError("accepted "+key)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for opt in ("generate","tamper"):parser.add_argument("--"+opt,action="store_true")
    args=parser.parse_args()
    c=compute()
    path=ROOT/"flag_cycles.json"
    if args.generate:path.write_text(json.dumps(c,separators=(",",":"))+"\n")
    verify(path.read_text(),c)
    print("matrices",len(c["entries"]),"types",len(c["spectra"]))
    for i,(n,row,hits) in enumerate(c["spectra"]):
        print(i,n,hits,*[" ".join(str(k)+"^"+str(v) for k,v in t) for t in row],sep=" | ")
    if args.tamper:tamper(c)
    print("VERIFIED Frobenius flag spectra")
