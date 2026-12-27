#!/usr/bin/env python3
"""Ternary degree twelve. Necessary constraints on the first two norm shells.
Use only finite fields, indicator functions and exact Fourier inversion.
"""
import argparse
from pathlib import Path
from itertools import product
from collections import Counter
import json
import sys
import tame_symmetric as tm
from tame_symmetric import G,O,ONE,ZERO,add12,check,verify,plus5,pos,orbits,orientations
ROOT=Path(__file__).resolve().parent
raw_h=tm.h_values


def h_values(B,l):
    check(l==12,"twelve-cycle on frequencies")
    q=[(B.e[j],0) for j in range(729//2,tm.N,728)]
    check(len(q)==730 and all(B.power(z,730)==tm.TWO for z in q),"norm fiber")
    return len(q),q.__getitem__


def norm(x):
    return (x[0]*x[0]-2*x[1]*x[1])%5


def mod_table(R,n):
    # Each extremal set is contained in a single level of the anisotropic norm.
    sets=[]
    for v in range(5):
        left={a for a in G if norm(a)==v}
        cyc=[]
        while left:
            a=min(left)
            row={pos(t,a) for t in orbits(R)}
            check(row<=left and len(row)==(n if v else 1),"orbits")
            cyc.append(row)
            left-=row
        for which in product((0,1),repeat=len(cyc)):
            if any(which):sets.append(set().union(*(s for s,b in zip(cyc,which) if b)))
    z=[(S,T) for S,T in product(sets,repeat=2) if not S&T]
    check(len(z)==(140 if n==3 else 20),"disjoint shell pairs "+str(len(z)))
    # A condition for a shift also covers the shifts rotated by R.
    moves=[]
    done=set()
    for d in G[1:]:
        if d in done:continue
        done.update(pos(r,d) for r in orbits(R))
        moves.append(d)
    req=[]
    for S,T in z:
        rows=[]
        for j,d in enumerate(moves):
            E=tuple(G.index(x) for x in G if x in S and plus5(x,d) in T)
            if not E:continue
            check(len(E)<=2,"two circles")
            if len(E)==2:
                x,y=[G[i] for i in E]
                L=tuple(G.index(plus5(x,((y[0]-x[0])*a,(y[1]-x[1])*a))) for a in range(5))
            else:L=()
            rows.append((j,E,L))
        check(rows,"some difference")
        req.append(rows)
    return moves,req


def compute(B,n,trial,verbose):
    R,=orientations(n)
    tm.h_values=h_values
    try:l,qvals,reps,diag,sites=tm.physical(B,n,R)
    finally:tm.h_values=raw_h
    moves,req=mod_table(R,n)
    order=[(p,j) for p,s in enumerate(sites) for j,u in enumerate(orbits(R)) if s!=O or not j]
    coords=[G.index(pos(sites[p],orbits(R)[j])) for p,j in order]
    shifts=[tuple(G.index(plus5(x,d)) for x in G) for d in moves]
    check(len(set(coords))==25 and len(coords)==25,"position representatives")
    hist=Counter()
    keep=[]
    stats=[0]*5
    for k,(seed,mass) in enumerate(reps):
        if trial and k>=200:break
        r=diag(seed)
        check(all(not v[1] and B.power(v,3**n)==v for v in r),"diagonal in position field")
        p=[0]*25
        for (s,j),i in zip(order,coords):
            a=r[s][0]
            for _ in range(j):a=B.c3[a]
            p[i]=a
        supp=sum((1<<i) for i,a in enumerate(p) if a)
        overlap=[sum(1<<i for i,b in enumerate(row) if p[i] and p[b]) for row in shifts]
        counts=[a.bit_count() for a in overlap]
        hist[(supp.bit_count(),min(counts))]+=1
        if k<8 or k%431==0:
            def total(it):
                q=0
                for x in it:q=add12(q,x)
                return q
            check(total(p)==1 and all(total(B.m(a,p[b]) for a,b in zip(p,row))==2
                                       for row in shifts),"diagonal correlation")
        stats[0]+=1
        if min(counts)>2: # only a singular two-point first term can work
            candidates=[i for i,row in enumerate(req) if all(len(E)==2 for j,E,L in row)]
        else:candidates=list(range(len(req)))
        if not candidates:continue
        stats[1]+=1
        def possible(j,E,L):
            t=overlap[j]
            if not any(t>>i&1 for i in E):return False
            if t==sum((1<<i) for i in E if t>>i&1):return True
            if len(E)==1:return False
            if any((t>>i&1) and i not in E for i in L):return False
            a,b=E
            return add12(B.m(p[a],p[shifts[j][a]]),B.m(p[b],p[shifts[j][b]]))==1
        keepers=[i for i in candidates if all(possible(*r) for r in req[i])]
        if keepers:
            stats[2]+=1
            stats[3]+=len(keepers)
            stats[4]+=mass
            keep.append([seed,keepers,p])
        if verbose and k%4000==0:print(n,k,stats,file=sys.stderr,flush=True)
    return dict(degree=n,position=list(R),fibers=qvals,reps=len(reps),pairs=len(req),
                hist=sorted([x,y,c] for (x,y),c in hist.items()),counts=stats,left=keep)


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","bool","omit","positions","counts","extra"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"cases":[],'+raw[1:]
        elif key in ("decimal","nan","bool"):bad='{"x":'+{"decimal":"1.0","nan":"NaN","bool":"true"}[key]+','+raw[1:]
        else:
            if key=="omit":q["cases"].pop()
            if key=="positions":q["cases"][0]["position"][0]^=1
            if key=="counts":q["cases"][0]["counts"][0]^=1
            if key=="extra":q["cases"][0]["x"]=0
            bad=json.dumps(q)
        check(raw!=bad,"mutation")
        try:verify(bad,c)
        except ValueError:print("REJECT",key)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for flag in ("trial","verbose","tamper","generate"):cli.add_argument("--"+flag,action="store_true")
    args=cli.parse_args()
    B=tm.Ext()
    cases=[]
    for n in (3,6):
        c=compute(B,n,args.trial,args.verbose)
        print(n,c["counts"],c["pairs"],c["hist"][:5],c["left"][:1],flush=True)
        cases.append(c)
    if not args.trial:
        path=ROOT/"norm_shell.json"
        out=dict(cases=cases)
        if args.generate:path.write_text(json.dumps(out,separators=(",",":"))+"\n")
        verify(path.read_text(),out)
        if args.tamper:tamper(out)
        print("VERIFIED norm shell necessary conditions")
