#!/usr/bin/env python3
"""An independent, fixed-point-free wild C3 inverted by a primitive lift.
Two invariant polarizations or a swapped pair. The finite-field kernels
are the same checked routines as in inertia_scalar and inertia_exchange.
"""
from pathlib import Path
from itertools import product
from collections import Counter
import argparse
import sys
import json
from inertia_scalar import (Field,UNIT,ORIGIN,check,verify,G,N,K,exp,norm,mul5,
    coefficients,equations,diagonal as profile,representatives,filter_all,fixed,literal)
from inertia_exchange import (D,PAIRS,ADD,plus,prod,mat,apply,scale,inverse,dual,cycles,
    split_transform,image,fixed_pairs,physical,diagonal,ORD,ID)

ROOT=Path(__file__).resolve().parent
T=(0,4,1,4)


def roots():
    # T on position is multiplication by one of the two order-three elements.
    h=next(x for x in G if x!=UNIT and mul5(mul5(x,x),x)==UNIT)
    check(norm(h)==1,"norm one")
    out=[]
    for a in G:
        if norm(a) not in (2,3):continue
        row=[]
        u=UNIT
        for j in range(3):
            v=u
            for k in range(8):
                row.append(v)
                v=mul5(a,(v[0],-v[1]%5))
            check(v==u,"eight-cycle")
            u=mul5(h,u)
        check(len(set(row))==24,"C3-times-C8")
        check(all(norm(v)==pow(norm(a),i,5) for i,v in enumerate(row)),"norm progression")
        out.append((a,row))
    check(len(out)==12,"twelve scalars")
    return out


def polar_cases():
    # A = [[0,C],[-m C^{-T},0]].  T on position, T^{-T} on modulation.
    def transpose(A):
        return A[0],A[2],A[1],A[3]
    mats=[A for A in product(range(5),repeat=4) if (A[0]*A[3]-A[1]*A[2])%5]
    cent=[A for A in mats if mat(A,T)==mat(T,A)]
    good=[A for A in mats if mat(T,A)==mat(A,transpose(T))]
    check(len(cent)==len(good)==24 and all(A==transpose(A) for A in good),"intertwiners")
    seen=set()
    cases=[]
    for C in good:
        if C in seen:continue
        orbit={mat(mat(q,C),transpose(q)) for q in cent}
        check(orbit<=set(good) and not(orbit&seen) and len(orbit)==12,"polar orbit")
        cases.append(C)
        seen.update(orbit)
    check(len(cases)==2 and len(seen)==24,"polar partition")
    return cases


def get_orbits(eps,choice):
    m=3*eps%5
    C=polar_cases()[choice]
    E=scale(-m,dual(C))
    R=scale(3,C)
    H=scale(-m,T)
    check(scale(-3,R)==C and scale(eps,dual(R))==E,"Fourier intertwiner")
    check(mat(C,E)==scale(-m,ID) and mat(E,C)==scale(-m,ID),"scalar square")
    check(mat(C,dual(T))==mat(inverse(T),C) and mat(E,T)==mat(inverse(dual(T)),E),
          "inverse action")
    return C,R,cycles(H),cycles(scale(-1,dual(H)))


def scalar(twist,verbose):
    B=Field()
    cases=[]
    for t,row in roots():
        idx={s:j%8 for j,s in enumerate(row)}
        check(all(norm(row[i])==pow(norm(t),i,5) for i in range(24)),"norm")
        pvals=diagonal(B,idx)
        for eps in (1,-1):
            if twist and norm(t)!=3*eps%5:continue
            X,Y=coefficients(idx,eps,twist)
            eq=equations(B,X,Y)
            steps=[list(z) for z,q in eq]
            obs=[]
            for i,(u,weight) in enumerate(representatives(pvals,twist)):
                p=B.log[u]
                pts=filter_all(B,fixed(B,eq[0][1],p))
                counts=[len(pts)]
                for x in (0,1,N-1,(i*137)%N,*pts):
                    check(literal(B,X,Y,p,x,eq[0][0])==(x in pts),"first literal")
                for a,q in eq[1:]:
                    coeff=fixed(B,q,p)
                    new=[]
                    for x in pts:
                        flag=B.zero((0,v*x+c) for v,c in coeff)
                        check(flag==literal(B,X,Y,p,x,a),"literal progression")
                        if flag:new.append(x)
                    pts=new
                    counts.append(len(pts))
                obs.append([u,weight,counts,pts])
            total=[len(obs)*N]+[sum(row[2][i] for row in obs) for i in range(24)]
            cases.append([list(t),eps,steps,pvals,obs,total])
            if verbose:print(list(t),eps,total[:5],total[-1],file=sys.stderr,flush=True)
    counts=[sum(r[-1][i] for r in cases) for i in range(25)]
    return dict(twist=twist,kappa=K,generator=B.g,rootlog=B.w,cases=cases,counts=counts)


def exchange(trans,choice,verbose):
    B=Field()
    eps=-1 if trans else 1
    S,R,orbits,dual=get_orbits(eps,choice)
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
    for key in ("duplicate","decimal","nan","bool","total","mode","case","omit","extra"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"mode":1,'+raw[1:]
        elif key in ("decimal","nan","bool"):bad='{"extra":'+{"decimal":"1.0","nan":"NaN","bool":"true"}[key]+','+raw[1:]
        else:
            if key=="total":q["totals"][0]+=1
            if key=="mode":q["mode"]="bad"
            if key=="case":q["results"][0]["new"]=[]
            if key=="omit":q["results"].pop()
            if key=="extra":q["extra"]=None
            bad=json.dumps(q)
        check(raw!=bad,"changed")
        try:verify(bad,c)
        except ValueError:print("REJECT",key)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--mode",required=True,choices=["plain","twist","direct","transpose"])
    for flag in ("generate","tamper","verbose"):cli.add_argument("--"+flag,action="store_true")
    args=cli.parse_args()
    if args.mode in ("plain","twist"):
        result=[scalar(int(args.mode=="twist"),args.verbose)]
        totals=result[0]["counts"]
    else:
        result=[exchange(args.mode=="transpose",k,args.verbose) for k in range(2)]
        totals=[sum(q["sources"] for q in result),sum(q["matched"] for q in result),
                sum(len(q["hits"]) for q in result)]
    out=dict(mode=args.mode,results=result,totals=totals)
    dest=ROOT/("inertia_normalizer_"+args.mode+".json")
    if args.generate:dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    print("totals",totals)
    if args.tamper:tamper(out)
    print("VERIFIED wild normalizer",args.mode)
