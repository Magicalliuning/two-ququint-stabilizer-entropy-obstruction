#!/usr/bin/env python3
"""Two distinct primitive quadratic factors of determinant 3*eps.
The semisimple order-24 operator interchanges two Lagrangians.
Use its square for the two twelve-cycles and the operator itself,
including the actual Fourier kernel, to relate eight-degree seeds.
"""
from itertools import product
from pathlib import Path
from collections import Counter
import argparse
import json
import sys
from inertia_ternary import D,PAIRS,prod,plus,exp,cube,W,ADD,MUL,I,K,check,field_checks,verify
from inertia_inverted import mat,apply
from inertia_scalar import Field,G,ORIGIN,add5,N

ROOT=Path(__file__).resolve().parent
ID=(1,0,0,1)
J=(0,4,1,0)
ORD=range(2)


def scale(a,M):
    return tuple(a*x%5 for x in M)


def inverse(M):
    a,b,c,d=M
    return scale(pow(a*d-b*c,-1,5),(d,-b,-c,a))


def dual(M):
    a,b,c,d=inverse(M)
    return a,c,b,d


def dot(a,b):
    return (a[0]*b[0]+a[1]*b[1])%5


def cycles(R):
    seen=set()
    out=[]
    for x in G:
        if x==ORIGIN or x in seen:continue
        row=[]
        t=x
        for j in range(12):
            row.append(t)
            t=apply(R,t)
        check(t==x and len(set(row))==12 and not seen&set(row),"twelve cycle")
        check(row[6]==tuple(-a%5 for a in x),"cycle negation")
        seen.update(row)
        out.append(row)
    check(len(out)==2 and len(seen)==24,"partition")
    return out


def total(seq):
    z=0
    for a in seq:z=plus(z,a)
    return z


def expand(orbits,seed,origin=1):
    out={ORIGIN:origin}
    for row,start in zip(orbits,seed):
        x=start
        for s in row:
            out[s]=x
            x=cube(cube(x))
        check(x==start,"seed returns")
    return out


def get_orbits(eps):
    m=3*eps%5
    b=2 if eps==1 else 1
    S=(0,-m%5,1,b)
    L=scale(3,J)
    C=mat(S,L)
    E=mat(inverse(L),S)
    R=scale(3,C)
    H=mat(S,S)
    check(scale(-3,R)==C and scale(eps,dual(R))==E,"Fourier operator")
    check(mat(C,E)==H and mat(E,C)==scale(-1,dual(H)),"operator square")
    check(mat(H,inverse(H))==ID,"inverse")
    return S,R,cycles(H),cycles(scale(-1,dual(H)))


def fft(vals,t,sgn):
    return total(prod(z,W[(sgn*dot(t,s))%5]) for s,z in vals.items())


def diagonal(orbits,dual_orbits):
    allowed=[x for x in D if exp(x,82)==2]
    check(len(allowed)==82,"norm class")
    samples=[r[0] for r in orbits]
    vectors=[]
    for k in ORD:
        t=[]
        for v in allowed:
            vals=expand(dual_orbits,(v,0) if not k else (0,v),0)
            points=tuple(fft(vals,s,-1) for s in samples)
            rec=expand(orbits,points,0)
            check(all(fft(vals,s,-1)==rec[s] for s in G),"diagonal interpolation")
            t.append(points)
        vectors.append(t)
    tab=[set() for _ in D]
    for a,b in product(*vectors):
        s,t=(plus(1,plus(x,y)) for x,y in zip(a,b))
        check(t not in tab[s],"diagonal distinct")
        tab[s].add(t)
    check(sum(map(len,tab))==6724,"diagonal size")
    return tab


def split_transform(orbits,R,sgn):
    # Map the two input seeds to the two Fourier values, with the constant
    # origin contribution omitted. Verify on a ternary basis in all positions.
    a=inverse(R)
    reps=[r[0] for r in orbits]
    tables=[]
    for j in ORD:
        tab=[(0,0)]
        for k in range(8):
            u=3**k
            seed=(0,u) if j else (u,0)
            vals=expand(orbits,seed,0)
            transformed={s:cube(z) for s,z in vals.items()}
            actual={s:fft(transformed,apply(a,s),sgn) for s in G}
            b=tuple(actual[s] for s in reps)
            check(actual==expand(orbits,b,0),"Fourier transform orbit")
            h=[tuple(map(plus,v,b)) for v in tab]
            tab+=h+[tuple(map(plus,v,b)) for v in h]
        check(len(tab)==6561,"all octic inputs")
        tables.append(tab)
    return tables


def image(tab,a,b):
    return tuple(plus(1,plus(x,y)) for x,y in zip(tab[0][a],tab[1][b]))


def fixed_pairs(tab):
    # Solve (a,b) = (1,1) + T1(a)+T2(b). Keep all coincidences.
    index={}
    for b in D:
        u,v=tab[1][b]
        key=(plus(1,u),plus(plus(1,v),prod(2,b)))
        index.setdefault(key,[]).append(b)
    out=[]
    for a in D:
        u,v=tab[0][a]
        key=(plus(a,prod(2,u)),prod(2,v))
        for b in index.get(key,()):
            check(image(tab,a,b)==(a,b),"fixed pair")
            out.append((a,b))
    check(len(out)==6561,"descent dimension")
    return out


def physical(orbits,X,Y,tags):
    x=expand(orbits,X)
    y=expand(orbits,Y)
    def corr(d,t):
        z=0
        for s in G:
            v=add5(s,d)
            a=prod(x[s],y[v])
            b=prod(y[add5(s,t)],x[add5(v,t)])
            z=plus(z,prod(a,b))
        return z
    for j,(a,b) in enumerate(tags):
        if corr(a,b)!=0:return j
    return len(tags)


def compute(trans,verbose):
    B=Field()
    eps=-1 if trans else 1
    S,R,orbits,dual=get_orbits(eps)
    allowed=diagonal(orbits,dual)
    P=split_transform(orbits,R,1)
    Q=split_transform(orbits,R,-1)
    if trans:
        for a,b in [(0,0)]+[(3**k if i==0 else 0,3**k if i==1 else 0) for i in ORD for k in range(8)]:
            check(image(P,*image(Q,a,b))==(a,b),"transposed closure")
        first=second=D
    else:
        first=fixed_pairs(P)
        second=fixed_pairs(Q)
    g=B.antilog*2
    logs=[B.log.get(i,-1) for i in D]
    limb0=[p[0] for p in PAIRS]
    limb1=[p[1] for p in PAIRS]
    low=[t[0] for t in Q[1]]
    high=[t[1] for t in Q[1]]
    good=[]
    sizes=[]
    for i,u in enumerate(first):
        n=len(good)
        if trans:
            a=i
            A=logs[a]
            s,t=plus(1,Q[0][i][0]),plus(1,Q[0][i][1])
            p,q=PAIRS[s]
            v,w=PAIRS[t]
            p,q,v,w=ADD[p],ADD[q],ADD[v],ADD[w]
            for b in second:
                r=low[b]
                c=p[limb0[r]]+81*q[limb1[r]]
                z=g[A+logs[c]] if a and c else 0
                if not allowed[z]:continue
                r=high[b]
                d=v[limb0[r]]+81*w[limb1[r]]
                h=g[logs[b]+logs[d]] if b and d else 0
                if h in allowed[z]:good.append((a,b,c,d))
        else:
            a,b=u
            A,B0=logs[a],logs[b]
            for c,d in second:
                z=g[A+logs[c]] if a and c else 0
                if not allowed[z]:continue
                h=g[B0+logs[d]] if b and d else 0
                if h in allowed[z]:good.append((a,b,c,d))
        sizes.append(len(good)-n)
        if verbose and i%1000==0:print("seed",i,len(good),file=sys.stderr,flush=True)
    tags=[(r[0],t) for r in orbits for t in G if t!=ORIGIN]
    hist=Counter()
    found=[]
    for a,b,c,d in good:
        X=(a,b)
        Y=(c,d)
        check(image(P,*(Y if trans else X))==X and image(Q,*(X if trans else Y))==Y,"two factors")
        check(prod(b,d) in allowed[prod(a,c)],"true products")
        n=physical(orbits,X,Y,tags)
        hist[n]+=1
        if n==len(tags):found.append([a,b,c,d])
    return dict(eps=eps,S=list(S),R=list(R),degree8=K,
                first=[list(r[0]) for r in orbits],omega=[list(r[0]) for r in dual],
                diag=sorted([a,b] for a,b in Counter(map(len,allowed)).items()),
                sources=len(first)*len(second),sizes=sizes,matched=len(good),
                tested=sorted([a,b] for a,b in hist.items()),hits=found)


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","bool","sign","matrix","count","diag","row","hit","omit"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"eps":0,'+raw[1:]
        elif key in ("decimal","nan","bool"):bad='{"extra":'+{"decimal":"1.0","nan":"NaN","bool":"true"}[key]+','+raw[1:]
        else:
            if key=="sign":q["eps"]*=-1
            if key=="matrix":q["R"][1]^=1
            if key=="count":q["matched"]+=1
            if key=="diag":q["diag"][0][1]+=1
            if key=="row":q["sizes"][373]^=1
            if key=="hit":q["hits"].append([1])
            if key=="omit":q["sizes"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"changed")
        try:verify(bad,c)
        except ValueError:print("REJECT",key)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for flag in ("generate","transpose","tamper","verbose"):cli.add_argument("--"+flag,action="store_true")
    args=cli.parse_args()
    out=compute(args.transpose,args.verbose)
    dest=ROOT/("inertia_exchange_transpose.json" if args.transpose else "inertia_exchange.json")
    if args.generate:dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    print("input",out["sources"],"diagonal",out["matched"],"failure index",out["tested"],"left",len(out["hits"]))
    if args.tamper:tamper(out)
    print("VERIFIED two distinct primitive planes",out["eps"])
