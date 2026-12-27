#!/usr/bin/env python3
"""Exact checks for the center/realignment identity and its strict constants.
The displacement and antiunitary phases are checked modulo five, before
specializing a fifth root; there is no sampling of complex vectors.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse
import json
from pole3 import verify
from realignment_check import G,lin,require,trace_tags

ROOT=Path(__file__).resolve().parent
V=tuple(product(G,repeat=2))


def dot(a,b):
    return (a[0]*b[0]+a[1]*b[1])%5


def pair(a,b):
    return (dot(a[1],b[0])-dot(b[1],a[0]))%5


def twice(x):
    return lin((2,x))


def B(a):
    return a[0],twice(a[1])


def center_tags():
    out=[]
    for u in G:
        obs=Counter()
        pred=Counter()
        for s,t in product(G,repeat=2):
            a=lin((1,s),(1,u),(1,t))
            b=lin((1,s),(1,u),(-1,t))
            c=lin((1,s),(1,t))
            d=lin((1,s),(-1,t))
            mid=lin((1,s),(3,u))
            obs[a,c,b,d,mid]+=1
            # H(-u,-2v)^2 has independent starting points s and t.
            tag=lin((-2,s),(-2,t),(2,u))
            pred[s,lin((1,s),(-1,u)),t,lin((1,t),(-1,u)),tag]+=1
        require(obs==pred,"T^t frequency identity")
        out.append([list(u),len(obs)])
    return out


def phases():
    raw=Counter()
    index=set()
    for b in V:
        u,v=b
        for s in G:
            # A D_b = D_(2b) A, A|s> = |2s> with conjugate scalars.
            a=lin((1,s),(3,u))
            c=lin((2,s),(1,u))
            require((dot(v,a)+dot(twice(v),c))%5==0,"antiunitary phase")
            require(twice(twice(s))==lin((-1,s)),"parity square")
        row=[]
        for g in V:
            # -3[-B g, B b]=[g,b]
            t=pair(g,b)
            require(t==(3*pair(B(g),B(b)))%5,"translation phase")
            raw[t]+=1
            row.append(t)
        index.add(bytes(row))
        counts=Counter(row)
        require(counts==({0:625} if b==V[0] else {j:125 for j in range(5)}),"character")
    require(len(index)==625,"nondegenerate")
    return [raw[i] for i in range(5)]


def bounds():
    Q=F(249,250)
    cost=(1-Q)*650/4
    require(cost==F(13,20),"line cost")
    low=F(5099,1000)*(25*F(199,200)-1)/2
    high=F(51,10)*12
    err=2*cost/(1+F(59,100))
    require(err==F(130,159),"rounding")
    margins=[Q-((1+F(199,200))/2)**2,
             26-F(5099,1000)**2,F(51,10)**2-26,
             1-cost-F(59,100)**2,low-60-err,64-high-err]
    require(min(margins)>0,"positive rational margins")
    require((1-Q)/2==F(1,500) and 1+F(624,26**2)==F(25,13),"energy")
    return [[a.numerator,a.denominator] for a in (cost,low,high,err,*margins)]


def compute():
    h=trace_tags()
    j=center_tags()
    return dict(center=j,traces=h,phases=phases(),fractions=bounds(),
                totals=[sum(t[1] for t in j),sum(t[2] for t in h),625*25,625**2])


def tamper(c):
    raw=json.dumps(c)
    for tag in ("duplicate","float","nan","boolean","omit","monomial","phase","margin","sum"):
        q=json.loads(raw)
        if tag=="duplicate":bad='{"totals":[],'+raw[1:]
        elif tag in ("float","nan","boolean"):
            bad=raw.replace("[[0, 0], 625]","[[0, "+{"float":"0.0","nan":"NaN","boolean":"false"}[tag]+"], 625]",1)
        else:
            if tag=="omit":q["center"].pop()
            if tag=="monomial":q["traces"][4][2]+=1
            if tag=="phase":q["phases"][3]-=1
            if tag=="margin":q["fractions"][-2][0]*=-1
            if tag=="sum":q["totals"][-1]-=1
            bad=json.dumps(q)
        require(raw!=bad,"changed")
        try:verify(bad,c)
        except ValueError as exc:print("REJECT",tag,exc)
        else:raise RuntimeError(tag)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    result=compute()
    dest=ROOT/"reflection_energy.json"
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("counts",result["totals"],"phases",result["phases"])
    print("bounds and margins",result["fractions"])
    if args.tamper:tamper(result)
    print("VERIFIED energy coefficients, phases, rational bounds")
